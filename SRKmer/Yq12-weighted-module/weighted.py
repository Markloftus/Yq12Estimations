#!/usr/bin/env python3
"""Quantitative repeat-marker models and length estimation."""
import argparse,csv,hashlib,json,math,os,sys,subprocess
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,os.environ.get('AMN_DIR',str(HERE.parent/'AMN-v1.0')))
import amn

def load_models():
    path=HERE/'weighted_panels.tsv'; metadata=json.loads((HERE/'training.json').read_text())
    if hashlib.sha256(path.read_bytes()).hexdigest()!=metadata['panel_sha256']: raise ValueError('Panel checksum mismatch')
    models={}
    with path.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            k=amn.canonical(r['kmer']); d=float(r['density_per_bp']); w=float(r['weight'])
            if not math.isfinite(d) or d<=0 or not math.isfinite(w) or w<=0: raise ValueError('Invalid weight or density')
            fam=models.setdefault(r['model'],{}).setdefault(r['family'],{})
            if k in fam: raise ValueError('Duplicate marker')
            fam[k]=(d,w)
    for model in models.values():
        if set(model)!= {'DYZ1','DYZ2'}: raise ValueError('Incomplete family panel')
        for family in model.values():
            if not math.isclose(sum(w for d,w in family.values()),1,abs_tol=1e-10): raise ValueError('Weights do not sum to one')
        if set(model['DYZ1'])&set(model['DYZ2']): raise ValueError('Nonexclusive marker')
    return models,metadata['panel_sha256']

def marker_rows(models,amn_rows):
    normal={amn.canonical(r['kmer']) for r in amn_rows}; target={k for model in models.values() for fam in model.values() for k in fam}
    if normal&target: raise ValueError('AMN overlaps repeat panel')
    return amn_rows+[{'kmer':k} for k in sorted(target)]

def estimate_model(counts,model,raw_depth):
    # Equal read-boundary and exact-match efficiencies assumed in ratio of 24-mer counts.
    out={}
    for f,markers in model.items():
        missing=set(markers)-set(counts)
        if missing: raise ValueError(f'{f}: missing {len(missing)} counts; missing is not zero')
        x=np.array([counts[k] for k in markers]); w=np.array([v[1] for v in markers.values()]); d=np.array([v[0] for v in markers.values()])
        if (x<0).any() or not np.isfinite(x).all() or (x!=np.floor(x)).any(): raise ValueError('Invalid counts')
        signal=float(np.sum(w*x/d)); out[f]={'weighted_signal_bp_times_depth':signal,'estimated_bp':signal/raw_depth if raw_depth>0 else None,'n_markers':len(x),'zero_weight_fraction':float(w[x==0].sum())}
    one,two=out['DYZ1'],out['DYZ2']; out['length_ratio']=one['weighted_signal_bp_times_depth']/two['weighted_signal_bp_times_depth'] if raw_depth>0 and two['weighted_signal_bp_times_depth']>0 else None
    out['DYZ1_plus_DYZ2_bp']=one['estimated_bp']+two['estimated_bp'] if raw_depth>0 else None
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__); g=p.add_mutually_exclusive_group(required=True);g.add_argument('--fastq');g.add_argument('--cram');p.add_argument('--reference');p.add_argument('--sample',required=True);p.add_argument('--run',required=True);p.add_argument('--threads',type=int,default=6);p.add_argument('--decode-threads',type=int,default=1);p.add_argument('--out',required=True);a=p.parse_args()
    if Path(a.out).exists():raise FileExistsError(a.out)
    models,sha=load_models(); ar=amn.load_panel(); rows=marker_rows(models,ar)
    if a.fastq: counts,info=amn.scan_records(amn.fastq_records(a.fastq),rows,a.threads); policy='all FASTQ records';source=a.fastq
    else:
        if not a.reference: p.error('--reference required for CRAM')
        proc=subprocess.Popen(['samtools','view','-@',str(a.decode_threads),'-F','0x900','-T',a.reference,a.cram],stdout=subprocess.PIPE)
        try:counts,info=amn.scan_records(amn.sam_records(proc.stdout),rows,a.threads)
        except BaseException:proc.kill();proc.wait();raise
        if proc.wait():raise RuntimeError('samtools failed')
        policy='primary records including duplicate/QCfail/unmapped, require sequence and quality';source=a.cram
    counts_by_kmer={amn.canonical(r['kmer']):int(v) for r,v in zip(rows,counts)}; dep=amn.estimate(counts[:750],info['eta_length'],rows=ar); truth={'HG00358':'N','HG03248':'E','HG01890':'A','HG02666':'A'}; holdout='holdout_'+truth[a.sample] if a.sample in truth else None
    selected={'full':estimate_model(counts_by_kmer,models['full'],dep['raw_mean'])}
    if holdout: selected[holdout]=estimate_model(counts_by_kmer,models[holdout],dep['raw_mean'])
    j=dict(version='1.0',sample=a.sample,run=a.run,input=source,read_policy=policy,input_statistics=info,panel_sha256=sha,AMN_panel_sha256=amn.PANEL_SHA,AMN=dep,benchmark_model=holdout,models=selected,counts=counts_by_kmer,limitations=['Raw AMN depth: common exact-match efficiencies assumed; no repeat-specific correction','Full model is not held out for benchmark samples','Only DYZ1 and DYZ2 estimated; sum is not total Yq12','No classification outputs used or altered'])
    amn.write_json(a.out,j); print(json.dumps(selected,indent=2)); print('Saved',a.out)
if __name__=='__main__':main()
