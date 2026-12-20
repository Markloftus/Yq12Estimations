"""AMN-normalized hybrid and exploratory satellite corrections (Methods S11)."""
import math, sys, os, csv, hashlib
from pathlib import Path
import numpy as np
from numba import types
from numba.typed import Dict
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'AMN-v1.0'))
sys.path.insert(0,str(HERE/'Yq12-weighted-module'))
# Force the bundled AMN path; avoid accidental external panel selection.
os.environ['AMN_DIR']=str(HERE/'AMN-v1.0')
import weighted
import amn
FAMILIES=('DYZ1','DYZ2','DYZ18','Yqhet_2k7bp','Yqhet_3k1bp','Unclassified')
def load_panels():
    models,sha=weighted.load_models(); ar=amn.load_panel(); rows=weighted.marker_rows(models,ar)
    if sha!='909cc2677c6b3e8ca2e0183ae0283126f62df2467503db72afcbefb69476c8ac' or len(rows)!=1840: raise ValueError('Unexpected weighted panel')
    return models,sha,ar,rows

def oriented_lookup(rows):
    lookup=Dict.empty(key_type=types.int64,value_type=types.int64)
    for i,row in enumerate(rows):
        s=amn.canonical(row['kmer']); f=amn.encode(s); r=0; x=f
        for _ in range(24): r=(r<<2)|(3-(x&3)); x>>=2
        for k in {f,r}:
            if k in lookup: raise ValueError('Duplicate marker orientation')
            lookup[k]=i
    return lookup

def family_estimate(entry,dep,w,units,duplicates=0):
    raw={f:entry[f+'_raw_bp'] for f in FAMILIES}
    if any(x<0 for x in raw.values()) or sum(raw.values())!=entry['Yq12_raw_bp']:raise ValueError('Classification length accounting mismatch')
    d=dep['apparent_mean']; flags=list(dep['qc']['flags'])
    if duplicates:flags.append('duplicate_read_headers_mixed_counting_scope')
    c={f:raw[f]/d if d else None for f in FAMILIES}
    total=entry['Yq12_raw_bp']/d if d else None
    combined=c['DYZ1']+c['DYZ2'] if d else None
    one=w['DYZ1']['estimated_bp']; two=combined-one if combined is not None and one is not None else None
    def valid(x):return x is not None and math.isfinite(x) and x>0
    status='ok'
    if not d:status='no_AMN_depth'
    elif duplicates:status='duplicate_headers_hybrid_not_reported'
    elif not valid(one) or not valid(two):status='nonpositive_hybrid_component'
    h=dict(c)
    if status=='ok':h.update(DYZ1=one,DYZ2=two)
    else:h.update(DYZ1=None,DYZ2=None)
    def decorate(f):
        a,b=f['DYZ1'],f['DYZ2'];r=a/b if a is not None and valid(b) else None
        return dict(family_length_bp=f, DYZ1_plus_DYZ2_bp=combined,Yq12_length_bp=total,DYZ1_DYZ2_length_ratio=r,DYZ1_copy_number=a/units['DYZ1'] if a is not None else None,DYZ2_copy_number=b/units['DYZ2'] if b is not None else None,DYZ1_DYZ2_copy_number_ratio=r*units['DYZ2']/units['DYZ1'] if r is not None else None)
    return dict(status=status,qc_flags=flags,classification_AMN=decorate(c),hybrid=decorate(h),hybrid_residual_candidate_bp=two)

SATELLITE_SHA='e7dae99b5389efd5d3bcb80bec6eb813d24515681b7fbeafdd4cb289c44a8ec7'

def load_satellite_panel():
    p=HERE/'satellite_panel.tsv'
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SATELLITE_SHA:raise ValueError('Satellite panel checksum mismatch')
    panel={'hsat3':{},'hsat1B':{}}
    with p.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            k=amn.canonical(r['kmer']); n=float(r['expected_diploid_count']); w=float(r['weight']); fam=panel[r['family']]
            if k in fam or not all(math.isfinite(v) and v>0 for v in (n,w)):raise ValueError('Invalid satellite panel')
            fam[k]=(n,w)
    if [len(panel[f]) for f in ('hsat3','hsat1B')]!=[2033,581] or set(panel['hsat3'])&set(panel['hsat1B']):raise ValueError('Invalid satellite panel size or overlap')
    if not all(math.isclose(sum(w for n,w in f.values()),1,abs_tol=1e-8) for f in panel.values()):raise ValueError('Satellite weights must sum to one')
    return panel

def extend_rows(rows,panel):
    # Deduplicate markers across panels.
    existing={amn.canonical(r['kmer']) for r in rows}
    extra=set().union(*(set(f) for f in panel.values()))-existing
    return rows+[{'kmer':k} for k in sorted(extra)]

def depth_estimate(counts,info,ar):
    if info['eta_length']>0:return amn.estimate(counts[:750],info['eta_length'],rows=ar)
    return dict(raw_mean=0.,apparent_mean=None,qc=dict(flags=['no_eligible_windows','zero_depth']),eta_length=info['eta_length'])

def satellite_recovery(counts,panel):
    out={}
    for f,markers in panel.items():
        signal=sum(w*counts[k]/n for k,(n,w) in markers.items())
        out[f]={'per_copy_depth':signal,'detected_markers':sum(counts[k]>0 for k in markers),'total_markers':len(markers),'zero_weight_fraction':sum(w for k,(n,w) in markers.items() if counts[k]==0)}
    return out

def corrected(e,dep,recovery,units):
    """Calculate fixed-weight SC-ratio and SC-absolute estimates."""
    def valid(x):return x is not None and math.isfinite(x) and x>0
    def unavailable(reason):return {'status':reason,'Yq12_length_bp':None,'family_length_bp':{f:None for f in FAMILIES},'DYZ1_copy_number':None,'DYZ2_copy_number':None,'DYZ1_DYZ2_length_ratio':None,'DYZ1_DYZ2_copy_number_ratio':None}
    reason=None
    if recovery is None:reason='disabled'
    elif e['status']!='ok':reason=e['status']
    elif e['qc_flags']:reason='AMN_QC_flagged'
    if reason:return {m:unavailable(reason) for m in ('SC-ratio','SC-absolute')}
    h=e['hybrid'];c=e['classification_AMN'];ca,cb=(c['family_length_bp'][f] for f in ('DYZ1','DYZ2'));total=h['Yq12_length_bp'];major=sum(h['family_length_bp'][f] for f in ('DYZ1','DYZ2'))
    h3=recovery['hsat3']['per_copy_depth'];h1=recovery['hsat1B']['per_copy_depth'];raw=dep['raw_mean']
    if not all(valid(x) for x in (ca,cb,total,major,h3,h1,raw)):
        return {m:unavailable('insufficient_satellite_or_classification_signal') for m in ('SC-ratio','SC-absolute')}
    def make(a,b,t):
        if not all(valid(x) for x in (a,b,t)):return unavailable('invalid_corrected_estimate')
        f=dict(h['family_length_bp'],DYZ1=a,DYZ2=b);r=a/b
        return dict(status='ok',family_length_bp=f,DYZ1_plus_DYZ2_bp=a+b,Yq12_length_bp=t,DYZ1_DYZ2_length_ratio=r,DYZ1_copy_number=a/units['DYZ1'],DYZ2_copy_number=b/units['DYZ2'],DYZ1_DYZ2_copy_number_ratio=r*units['DYZ2']/units['DYZ1'])
    r=(ca/cb)*(h1/h3); a=ca*raw/h3; b=cb*raw/h1
    return {'SC-ratio':make(major*r/(1+r),major/(1+r),total),'SC-absolute':make(a,b,total-major+a+b)}

def make_result(summary,marker_counts,info,models,sha,ar,rows,dep,panel,model='full',details=False):
    if len(marker_counts)!=len(rows):raise ValueError('Incorrect marker count vector')
    if info['records']!=summary['input_statistics']['FASTQ_records'] or info['bases']!=summary['input_statistics']['FASTQ_bases']:raise ValueError('Record accounting mismatch')
    counts={amn.canonical(r['kmer']):int(n) for r,n in zip(rows,marker_counts)}
    w=weighted.estimate_model(counts,models[model],dep['raw_mean']); recovery=satellite_recovery(counts,panel) if panel is not None else None
    by_cutoff={cut:family_estimate(e,dep,w,summary['subunit_lengths_bp'],summary['input_statistics']['duplicate_header_records']) for cut,e in summary['estimates'].items()}
    cut='0.6' if '0.6' in by_cutoff else min(by_cutoff,key=float)
    all_est={k:{'hybrid':dict(status=e['status'],**e['hybrid']),**corrected(e,dep,recovery,summary['subunit_lengths_bp'])} for k,e in by_cutoff.items()}
    e=by_cutoff[cut]; estimates=all_est[cut]
    # Format estimates with explicit units and family-level lengths.
    def compact(v):
        return {k:v.get(k) for k in ('status','Yq12_length_bp','family_length_bp','DYZ1_copy_number','DYZ2_copy_number','DYZ1_DYZ2_copy_number_ratio','DYZ1_DYZ2_length_ratio')}
    qc=list(e['qc_flags'])
    if cut!='0.6':qc.append('nonstandard_cutoff')
    if panel is not None and any(estimates[m]['status']!='ok' for m in ('SC-ratio','SC-absolute')):qc.append('satellite_correction_unavailable')
    if e['status']!='ok':qc.append(e['status'])
    out={'LRKmer_version':'1.0','sample':summary['sample'],'input_format':summary['input_format'],'cutoff':float(cut),'recommended_method':'hybrid','satellite_corrections_exploratory':True,'weighted_model':model,'sequencing_depth_x':dep['apparent_mean'],'subunit_lengths_bp':summary['subunit_lengths_bp'],'estimates':{k:compact(v) for k,v in estimates.items()},'qc':{'flags':list(dict.fromkeys(qc)),'reads_processed':info['records'],'bases_processed':info['bases'],'Yq12_reads_retained':summary['estimates'][cut]['read_count'],'AMN_raw_mean':dep['raw_mean'],'AMN_zero_marker_fraction':dep['qc'].get('zero_fraction'),'weighted_DYZ1_zero_weight_fraction':w['DYZ1']['zero_weight_fraction'],'weighted_DYZ2_zero_weight_fraction':w['DYZ2']['zero_weight_fraction'],'duplicate_read_headers':summary['input_statistics']['duplicate_header_records'],'satellite_recovery':recovery},'panel_sha256':{'AMN':amn.PANEL_SHA,'weighted':sha,'satellite':SATELLITE_SHA if panel is not None else None}}
    if len(all_est)>1:out['other_cutoffs']={k:{m:compact(v) for m,v in val.items()} for k,val in all_est.items() if k!=cut}
    if details:
        out['details']={'AMN':dep,'marker_counts':counts,'marker_input_statistics':info,'weighted':w,'classification_AMN_by_cutoff':{k:v['classification_AMN'] for k,v in by_cutoff.items()},'raw_and_classification_by_cutoff':summary['estimates'],'hybrid_status_by_cutoff':{k:{'status':v['status'],'qc_flags':v['qc_flags']} for k,v in by_cutoff.items()},'run_metadata':{k:v for k,v in summary.items() if k not in ('estimates','specificity_calibration')}}
        if 'specificity_calibration' in summary:out['details']['specificity_calibration']=summary['specificity_calibration']
    return out
