"""Shared postprocessing of raw primary classified bases and exact marker counts."""
import hashlib,json,math,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'Yq12-weighted-module'))
sys.path.insert(0,str(HERE/'AMN-v1.0'))
import amn,weighted
NAMES=['DYZ1','DYZ2','DYZ18','Yqhet_2k7bp','Yqhet_3k1bp','Unclassified']
UNITS={'DYZ1':3478.9225028767833,'DYZ2':2405.612433231224}
def load():
    models,sha=weighted.load_models(); rows=amn.load_panel()
    marker_rows=weighted.marker_rows(models,rows); keys=[amn.canonical(r['kmer']) for r in marker_rows]
    ratio_file=HERE/'ratio_models.json'; ratio=json.loads(ratio_file.read_text())
    if ratio['alpha']!=.25 or ratio['final_ratio_scalar'] is not None:raise ValueError('Unexpected ratio model')
    for name,rm in ratio['models'].items():
        for f in ('DYZ1','DYZ2'):
            v=rm['families'][f]; d=np.asarray(v['density_per_bp']); w=np.asarray(v['weights']); k=v['kmers']
            if not (len(k)==len(d)==len(w) and set(k)<=set(keys) and np.isfinite(d).all() and (d>0).all() and np.isfinite(w).all() and (w>=0).all() and np.isclose(w.sum(),1)):raise ValueError('Invalid ratio weights')
    return models,rows,marker_rows,keys,ratio,sha,hashlib.sha256(ratio_file.read_bytes()).hexdigest()
def report_lengths(v):
    if v is None:return None
    a,b=v['DYZ1'],v['DYZ2'];c1=a/UNITS['DYZ1'];c2=b/UNITS['DYZ2']
    return dict(class_length_bp=v,Yq12_length_bp=sum(v[k] for k in NAMES[:-1]),DYZ1_DYZ2_length_bp=a+b,DYZ1_length_ratio=a/b if b>0 else None,DYZ1_copy_number=c1,DYZ2_copy_number=c2,DYZ1_DYZ2_ratio=c1/c2 if c2>0 else None)
def calculate(bp,counts,info,loaded,group='full'):
    models,rows,marker_rows,keys,ratio,sha,ratio_sha=loaded
    if set(counts)!=set(keys):raise ValueError('Marker count universe mismatch')
    depth=amn.estimate([counts[k] for k in keys[:750]],info['eta_length'],rows=rows)
    model='full' if group=='full' else 'holdout_'+group
    if model not in models:raise ValueError('Unknown weighted model group')
    w=weighted.estimate_model(counts,models[model],depth['raw_mean']); c=amn.rescale(bp,depth['apparent_mean']); flags=list(depth['qc']['flags']); est={}
    est['classification_AMN']=report_lengths(c)
    R=bp['DYZ1']/bp['DYZ2'] if bp['DYZ1']>0 and bp['DYZ2']>0 else None
    W=w['DYZ1_plus_DYZ2_bp']
    est['weighted']=None; est['hybrid_uncalibrated']=None; est['hybrid_optimized']=None; ratio_details=None
    if c is not None and W is not None:
        est['weighted']=report_lengths(dict(c,DYZ1=w['DYZ1']['estimated_bp'],DYZ2=w['DYZ2']['estimated_bp']))
        if R is not None and W>0:
            d2=W/(1+R); est['hybrid_uncalibrated']=report_lengths(dict(c,DYZ1=W-d2,DYZ2=d2))
            logs=[]; dropout=[]
            for f in ('DYZ1','DYZ2'):
                v=ratio['models'][model]['families'][f]; obs=np.array([counts[k] for k in v['kmers']],float); weights=np.asarray(v['weights']); density=np.asarray(v['density_per_bp'])
                logs.append(float(weights@np.log(np.maximum(obs,ratio['zero_pseudocount'])/density)))
                dropout.append(float(weights[obs==0].sum()))
            ratio_details=dict(classification_ratio=R,marker_ratio=math.exp(logs[0]-logs[1]),marker_fraction=ratio['alpha'],zero_weight_fractions=dict(zip(('DYZ1','DYZ2'),dropout)),final_ratio_scalar=None)
            if max(dropout)>.25:flags.append('optimized_ratio_marker_dropout_exploratory')
            if max(dropout)<1-1e-12:
                r=math.exp((1-ratio['alpha'])*math.log(R)+ratio['alpha']*(logs[0]-logs[1])); d2=W/(1+r); est['hybrid_optimized']=report_lengths(dict(c,DYZ1=W-d2,DYZ2=d2))
    if R is None:flags.append('ratio_not_estimable_both_classified_families_required')
    if W is None or W<=0:flags.append('weighted_combined_unavailable')
    if any(w[f]['zero_weight_fraction']>.25 for f in ('DYZ1','DYZ2')):flags.append('weighted_marker_dropout_exploratory')
    return dict(AMN=depth,input_statistics=info,weighted=w,estimates=est,marker_counts=counts,marker_panel_sha256=sha,AMN_panel_sha256=amn.PANEL_SHA,empirical_calibration_applied=False,ratio_weights_learned_from_sequencing_benchmarks=True,ratio_model_sha256=ratio_sha,ratio_details=ratio_details,weighted_model=model,qc_flags=flags)
