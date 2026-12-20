#!/usr/bin/env python3
"""SRKmer v1.0: classify short reads and count normalization and quantitative markers.
"""
import argparse, hashlib, json, math, sys, os, time
from pathlib import Path
import numpy as np
import estimators as est
from numba import get_num_threads
from numba import njit, prange, types, set_num_threads
from numba.typed import Dict

LABELS = ['DYZ1_Yq','DYZ2_Con','DYZ18_Yq','Yqhet_2k7bp','Yqhet_3k1bp']
NAMES = ['DYZ1','DYZ2','DYZ18','Yqhet_2k7bp','Yqhet_3k1bp','Unclassified']
VERSION="1.0"
DYZ1_UNIT_BP=3478.9225028767833
DYZ2_UNIT_BP=2405.612433231224
PACKAGE=Path(__file__).resolve().parent
K=24
MASK=(1<<(2*K))-1
BASE=np.full(256,-1,dtype=np.int8)
for c,v in zip(b'ACGTacgt',[0,1,2,3]*2): BASE[c]=v

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
    return h.hexdigest()

def load_codes(path):
    codes=[]
    with open(path) as f:
        for line in f:
            k=line.strip().upper()
            if not k: continue
            if len(k)!=K or set(k)-set('ACGT'): raise ValueError(f'Invalid 24-mer in {path}: {k}')
            code=0
            for b in k: code=(code<<2)|'ACGT'.index(b)
            codes.append(code)
    if not codes: raise ValueError(f'Empty library: {path}')
    return np.asarray(codes,dtype=np.int64)

@njit
def build_lookup(known,parent):
    idx=Dict.empty(key_type=types.int64,value_type=types.int32)
    gate=Dict.empty(key_type=types.int64,value_type=types.int8)
    for i in range(len(known)): idx[known[i]]=np.int32(i)
    for c in parent: gate[c]=np.int8(0)
    return idx,gate

@njit
def classify(seq,qual,idx,gate,logs,train,parent_q,class_q,min_hits,min_fraction,min_support,margin):
    n=len(seq); code=0; good=0; hits=0; parent_seen=False
    # Gate prepass: skip expensive frequency lookups on noncandidate reads.
    for p in range(n):
        b=BASE[seq[p]]
        if b<0 or qual[p]<parent_q+33:
            good=0; code=0; continue
        code=((code<<2)|b)&MASK; good+=1
        if good<K: continue
        if code in gate:
            parent_seen=True
            break
    if not parent_seen: return -1,0
    code=0; good=0
    scores=np.zeros(5,np.float64); support=np.zeros(5,np.int64)
    for p in range(n):
        b=BASE[seq[p]]
        if b<0 or qual[p]<class_q+33:
            good=0; code=0; continue
        code=((code<<2)|b)&MASK; good+=1
        if good<K: continue
        if code in idx:
            j=idx[code]; bits=train[j]
            if bits==0: continue
            hits+=1
            for f in range(5):
                scores[f]+=logs[j,f]
                if bits&(1<<f): support[f]+=1
    if hits<min_hits or hits<min_fraction*(n-K+1): return 5,hits
    best=0
    for f in range(1,5):
        if scores[f]>scores[best]: best=f
    second=-np.inf
    for f in range(5):
        if f!=best and scores[f]>second: second=scores[f]
    if (scores[best]>second and scores[best]-second>=margin*hits
        and support[best]>=min_support*hits): return best,hits
    return 5,hits

@njit
def canonical(code):
    v=code; rev=0
    for _ in range(K):
        rev=(rev<<2)|(3-(v&3)); v>>=2
    return min(code,rev)

@njit
def canonical_array(codes):
    out=np.empty(len(codes),np.int64)
    for i in range(len(codes)): out[i]=canonical(codes[i])
    return out

@njit
def passes_specific(seq,qual,idx,specific,qmin,min_windows,min_distinct):
    # Count quality-filtered Y-specific windows and distinct canonical k-mers.
    code=0; good=0; hits=0; ns=0
    seen=np.empty(min_distinct,np.int64)
    for p in range(len(seq)):
        b=BASE[seq[p]]
        if b<0 or qual[p]<qmin+33:
            good=0; code=0; continue
        code=((code<<2)|b)&MASK; good+=1
        if good<K or code not in idx: continue
        if not specific[idx[code]]: continue
        hits+=1
        if ns<min_distinct:
            c=canonical(code); new=True
            for i in range(ns):
                if seen[i]==c: new=False; break
            if new:
                seen[ns]=c; ns+=1
        if hits>=min_windows and ns>=min_distinct: return True
    return False

@njit(parallel=True)
def scan_batch(seq,qual,offset,idx,gate,logs,train,parent_q,class_q,specific_q,min_hits,min_fraction,min_support,margin,specific,min_windows,min_distinct):
    n=len(offset)-1
    labels=np.empty(n,np.int8); hits=np.empty(n,np.int32)
    passed=np.zeros(n,np.bool_)
    for i in prange(n):
        a,b=offset[i],offset[i+1]
        labels[i],hits[i]=classify(seq[a:b],qual[a:b],idx,gate,logs,train,parent_q,class_q,min_hits,min_fraction,min_support,margin)
        if labels[i]>=0:
            passed[i]=passes_specific(seq[a:b],qual[a:b],idx,specific,specific_q,min_windows,min_distinct)
    return labels,hits,passed

@njit(parallel=True)
def count_markers(seq,off,flags,lookup,n,workers):
    # Accumulate lane-local marker counts without base-quality filtering.
    partial=np.zeros((workers,n),np.int64)
    for lane in prange(workers):
        for i in range(lane,len(flags),workers):
            if flags[i]&0x900:continue
            f=0;r=0;valid=0
            for p in range(off[i],off[i+1]):
                v=BASE[seq[p]]
                if v<0:f=0;r=0;valid=0;continue
                f=((f<<2)|v)&MASK;r=(r>>2)|((3-v)<<46);valid+=1
                if valid>=K:
                    code=min(f,r)
                    if code in lookup:partial[lane,lookup[code]]+=1
    return partial.sum(axis=0)

@njit(inline='always')
def screen_hash(code, mask):
    return (code ^ (code >> 24) ^ (code >> 12)) & mask

@njit
def make_screen(lookup, bits):
    table = np.zeros(1 << (bits-3), np.uint8)
    mask = (1 << bits)-1
    for code in lookup:
        h = screen_hash(code, mask)
        table[h >> 3] |= np.uint8(1 << (h & 7))
    return table

@njit(inline='always')
def maybe_present(code, table):
    h = screen_hash(code, len(table)*8-1)
    return (table[h >> 3] & (1 << (h & 7))) != 0

@njit
def classify_screened(seq,qual,idx,gate,logs,train,parent_q,class_q,min_hits,min_fraction,min_support,margin,gate_screen):
    n=len(seq); code=0; good=0; hits=0; parent_seen=False
    # Gate prepass: skip expensive frequency lookups on noncandidate reads.
    for p in range(n):
        b=BASE[seq[p]]
        if b<0 or qual[p]<parent_q+33:
            good=0; code=0; continue
        code=((code<<2)|b)&MASK; good+=1
        if good<K: continue
        if maybe_present(code,gate_screen) and code in gate:
            parent_seen=True
            break
    if not parent_seen: return -1,0
    code=0; good=0
    scores=np.zeros(5,np.float64); support=np.zeros(5,np.int64)
    for p in range(n):
        b=BASE[seq[p]]
        if b<0 or qual[p]<class_q+33:
            good=0; code=0; continue
        code=((code<<2)|b)&MASK; good+=1
        if good<K: continue
        if code in idx:
            j=idx[code]; bits=train[j]
            if bits==0: continue
            hits+=1
            for f in range(5):
                scores[f]+=logs[j,f]
                if bits&(1<<f): support[f]+=1
    if hits<min_hits or hits<min_fraction*(n-K+1): return 5,hits
    best=0
    for f in range(1,5):
        if scores[f]>scores[best]: best=f
    second=-np.inf
    for f in range(5):
        if f!=best and scores[f]>second: second=scores[f]
    if (scores[best]>second and scores[best]-second>=margin*hits
        and support[best]>=min_support*hits): return best,hits
    return 5,hits

@njit(parallel=True)
def scan_batch_screened(seq,qual,offset,idx,gate,logs,train,parent_q,class_q,specific_q,min_hits,min_fraction,min_support,margin,specific,min_windows,min_distinct,gate_screen):
    n=len(offset)-1
    labels=np.empty(n,np.int8); hits=np.empty(n,np.int32)
    passed=np.zeros(n,np.bool_)
    for i in prange(n):
        a,b=offset[i],offset[i+1]
        labels[i],hits[i]=classify_screened(seq[a:b],qual[a:b],idx,gate,logs,train,parent_q,class_q,min_hits,min_fraction,min_support,margin,gate_screen)
        if labels[i]>=0:
            passed[i]=passes_specific(seq[a:b],qual[a:b],idx,specific,specific_q,min_windows,min_distinct)
    return labels,hits,passed

@njit(parallel=True)
def count_markers_screened(seq,off,flags,lookup,n,workers,marker_screen):
    # Accumulate lane-local marker counts without base-quality filtering.
    partial=np.zeros((workers,n),np.int64)
    for lane in prange(workers):
        for i in range(lane,len(flags),workers):
            if flags[i]&0x900:continue
            f=0;r=0;valid=0
            for p in range(off[i],off[i+1]):
                v=BASE[seq[p]]
                if v<0:f=0;r=0;valid=0;continue
                f=((f<<2)|v)&MASK;r=(r>>2)|((3-v)<<46);valid+=1
                if valid>=K:
                    code=min(f,r)
                    if maybe_present(code,marker_screen) and code in lookup:partial[lane,lookup[code]]+=1
    return partial.sum(axis=0)

def main(records=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent',default=PACKAGE/'yq12_CombinedUnion_1.0.txt',type=Path)
    p.add_argument('--cache-dir',default=PACKAGE/'cache',type=Path)
    p.add_argument("--require-locked-classifier",action="store_true",help="Verify classifier libraries against classifier_lock.json")
    p.add_argument("--benchmark-holdout",default="full",help="Explicit held-out weighted model for replay; full for new samples")
    p.add_argument("--estimator",choices=["hybrid_optimized","hybrid_uncalibrated","classification_AMN","weighted"],default="hybrid_optimized")
    p.add_argument('--out',required=True,type=Path); p.add_argument('--threads',type=int,default=8)
    p.add_argument("--version",action="version",version=VERSION)
    a=p.parse_args()
    mode=os.environ.get('SRK_SCREEN_MODE','both')
    if mode not in ('original','gate','marker','both'): raise ValueError('Invalid SRK_SCREEN_MODE')
    batch_size=int(os.environ.get('SRK_BATCH_SIZE','8192'))
    if batch_size<1: raise ValueError('Invalid SRK_BATCH_SIZE')
    start=time.perf_counter()
    profile=dict(classify_s=0.0,markers_s=0.0,batch_s=0.0,batches=0)
    # Set candidate detection, repeat classification and specificity thresholds.
    a.parent_q=20; a.class_q=10; a.specific_q=20
    a.min_hits=20; a.min_fraction=.10; a.min_support=.70; a.log_margin=.05; a.smoothing=.01
    a.min_y_specific_windows=5; a.min_y_specific_distinct=2
    if a.threads<1: p.error('Need positive thread count')
    if a.out.exists(): p.error(f'Output already exists: {a.out}')
    set_num_threads(a.threads)
    kp=a.cache_dir/'known_k24.npy'; fp=a.cache_dir/'known_frequency_k24.npy'; mp=fp.with_suffix('.json')
    known=np.load(kp,mmap_mode='r',allow_pickle=False); freq=np.load(fp,mmap_mode='r',allow_pickle=False)
    meta=json.loads(mp.read_text()); kh=sha(kp); fh=sha(fp)
    if (known.ndim!=1 or known.dtype!=np.int64 or np.any(known[1:]<=known[:-1]) or len(known)>=2**31 or freq.shape!=(len(known),5) or freq.dtype!=np.uint32 or meta.get('k')!=24 or meta.get('known_size')!=len(known) or meta.get('known_sha256')!=kh or meta.get('frequency_sha256')!=fh or meta.get('family_labels')!=LABELS): raise ValueError('Frequency cache/metadata mismatch')
    sp=a.cache_dir/'Y_specific_mask_k24.npy'; smp=a.cache_dir/'Y_specific_k24.json'
    specific=np.load(sp,allow_pickle=False); sm=json.loads(smp.read_text()); sh=sha(sp)
    if (specific.dtype!=np.bool_ or specific.shape!=known.shape or sm.get('k')!=24 or sm.get('known_size')!=len(known) or sm.get('known_sha256')!=kh or sm.get('files_sha256',{}).get('Y_specific_mask_k24.npy')!=sh or sm.get('retained_encoded_entries')!=int(specific.sum()) or not specific.any()): raise ValueError('Y-specific mask shape, dtype, count or checksum mismatch')
    if a.require_locked_classifier:
        lock=json.loads((PACKAGE/"classifier_lock.json").read_text())
        observed=dict(parent_sha256=sha(a.parent),known_sha256=kh,frequency_sha256=fh,specific_mask_sha256=sh,specific_metadata_sha256=sha(smp),frequency_metadata_sha256=sha(mp))
        if lock!=observed: raise ValueError("Classifier library checksum mismatch; use the validated parent and cache files")
    canon=canonical_array(known)
    if np.intersect1d(canon[specific],canon[~specific]).size: raise ValueError('Inconsistent reverse-complement specificity mask')
    del canon
    denom=np.asarray(meta['matched_windows'],dtype=np.float64)
    if denom.shape!=(5,) or not np.all(np.isfinite(denom)&(denom>0)): raise ValueError('Invalid denominators')
    logs=np.zeros((len(known),5),np.float32); train=np.zeros(len(known),np.uint8)
    for lo in range(0,len(known),250000):
        hi=min(len(known),lo+250000); count=freq[lo:hi]
        for j in range(5): train[lo:hi]|=(count[:,j]>0).astype(np.uint8)*(1<<j)
        prob=count.astype(np.float64)/denom
        background=prob.mean(axis=1)
        prob*=1-a.smoothing; prob+=a.smoothing*background[:,None]
        np.log(prob,out=logs[lo:hi],where=prob>0)
    idx,gate=build_lookup(known,load_codes(a.parent))
    loaded=est.load(); keys=loaded[3]; marker_lookup=est.amn.make_lookup(loaded[2]); marker_counts=np.zeros(len(keys),np.int64)
    gate_screen=make_screen(gate,24) if mode in ('gate','both') else None
    marker_screen=make_screen(marker_lookup,18) if mode in ('marker','both') else None
    primary_n=primary_bp=primary_windows=0
    print('Frequency and Y-specific caches verified; scanning all alignment records...',file=sys.stderr,flush=True)
    # Rows: all alignment records and primary only. Columns: five families + unclassified.
    counts=np.zeros((2,6),np.int64); bases=counts.copy(); hit_sums=counts.copy()
    pre_gate_counts=counts.copy(); rejected_counts=counts.copy(); rejected_bases=counts.copy()
    seqs=[]; quals=[]; flags=[]; offsets=[0]; total=missing=0
    scan_start=time.perf_counter()
    def consume():
        nonlocal primary_n,primary_bp,primary_windows
        if not flags: return
        bt=time.perf_counter()
        off=np.asarray(offsets,dtype=np.int64)
        sb=np.frombuffer(b''.join(seqs),dtype=np.uint8); qb=np.frombuffer(b''.join(quals),dtype=np.uint8); fl=np.asarray(flags,dtype=np.int64)
        t=time.perf_counter()
        if gate_screen is not None:
            lab,hit,spec_pass=scan_batch_screened(sb,qb,off,idx,gate,logs,train,a.parent_q,a.class_q,a.specific_q,a.min_hits,a.min_fraction,a.min_support,a.log_margin,specific,a.min_y_specific_windows,a.min_y_specific_distinct,gate_screen)
        else:
            lab,hit,spec_pass=scan_batch(sb,qb,off,idx,gate,logs,train,a.parent_q,a.class_q,a.specific_q,a.min_hits,a.min_fraction,a.min_support,a.log_margin,specific,a.min_y_specific_windows,a.min_y_specific_distinct)
        profile["classify_s"]+=time.perf_counter()-t
        lens=np.diff(off); eligible=(fl&0x900)==0
        t=time.perf_counter()
        if marker_screen is not None:
            marker_counts[:]+=count_markers_screened(sb,off,fl,marker_lookup,len(keys),get_num_threads(),marker_screen)
        else:
            marker_counts[:]+=count_markers(sb,off,fl,marker_lookup,len(keys),get_num_threads())
        profile["markers_s"]+=time.perf_counter()-t
        primary_n+=int(eligible.sum());primary_bp+=int(lens[eligible].sum());primary_windows+=int(np.maximum(lens[eligible]-23,0).sum())
        valid=lab>=0
        pre_gate=valid
        accepted=pre_gate & spec_pass
        for row,mask in enumerate([pre_gate,pre_gate&((fl&0x900)==0)]):
            np.add.at(pre_gate_counts[row],lab[mask],1)
            rej=mask & ~spec_pass
            np.add.at(rejected_counts[row],lab[rej],1)
            np.add.at(rejected_bases[row],lab[rej],lens[rej])
        for row,mask in enumerate([accepted,accepted&((fl&0x900)==0)]):
            np.add.at(counts[row],lab[mask],1); np.add.at(bases[row],lab[mask],lens[mask]); np.add.at(hit_sums[row],lab[mask],hit[mask])
        seqs.clear(); quals.clear(); flags.clear(); offsets[:]=[0]
        profile["batch_s"]+=time.perf_counter()-bt
        profile["batches"]+=1
    for item in sys.stdin.buffer if records is None else records:
        if records is None:
            if item.startswith(b'@'): continue
            fields=item.rstrip(b'\r\n').split(b'\t',11)
            if len(fields)<11: raise ValueError('Expected SAM records from samtools view')
            s,q=fields[9:11]
            flag=fields[1]
        else:
            flag,s,q=item
        total+=1
        if s is None or q is None or s==b'*' or q==b'*':
            missing+=1; continue
        if len(s)!=len(q): raise ValueError('Sequence/quality length mismatch')
        seqs.append(s); quals.append(q); flags.append(int(flag)); offsets.append(offsets[-1]+len(s))
        if len(flags)>=batch_size: consume()
    consume()
    profile["scan_wall_s"]=time.perf_counter()-scan_start
    profile["input_parse_or_wait_s"]=profile["scan_wall_s"]-profile["batch_s"]
    if total==0: raise ValueError('No input records')
    if primary_bp<=0 or primary_windows<=0: raise ValueError("No eligible primary sequence windows")
    info=dict(records=primary_n,bases=primary_bp,possible_24mer_windows=primary_windows,eta_length=primary_windows/primary_bp)
    extension=est.calculate(dict(zip(NAMES,map(int,bases[1]))),dict(zip(keys,map(int,marker_counts))),info,loaded,a.benchmark_holdout)
    a.depth=extension["AMN"]["apparent_mean"]
    def report(i):
        bp={n:int(b) for n,b in zip(NAMES,bases[i])}; lengths={n:b/a.depth if a.depth else None for n,b in bp.items()}
        if a.depth is None:
            return dict(class_raw_bp=bp,class_records=dict(zip(NAMES,map(int,counts[i]))),class_length_bp=lengths,Yq12_length_bp=None,DYZ1_DYZ2_ratio=None,normalization_unavailable=True)
        c1=lengths['DYZ1']/DYZ1_UNIT_BP; c2=lengths['DYZ2']/DYZ2_UNIT_BP
        return dict(pre_specific_gate_records=int(pre_gate_counts[i].sum()),specific_gate_rejected_records=int(rejected_counts[i].sum()),specific_gate_rejected_class_records=dict(zip(NAMES,map(int,rejected_counts[i]))),specific_gate_rejected_class_raw_bp=dict(zip(NAMES,map(int,rejected_bases[i]))),specific_gate_rejected_class_length_bp={n:float(b/a.depth) for n,b in zip(NAMES,rejected_bases[i])},parent_detected_records=int(counts[i].sum()),parent_detected_raw_bp=int(bases[i].sum()),parent_detected_length_bp=float(bases[i].sum()/a.depth),class_records=dict(zip(NAMES,map(int,counts[i]))),class_raw_bp=bp,class_length_bp=lengths,Yq12_length_bp=sum(lengths[n] for n in NAMES[:-1]),classified_all_families_length_bp=sum(lengths[n] for n in NAMES[:-1]),Yq12_including_unclassified_length_bp=float(bases[i].sum()/a.depth),unclassified_length_bp=lengths['Unclassified'],DYZ1_DYZ2_length_bp=lengths['DYZ1']+lengths['DYZ2'],DYZ1_copy_number=c1,DYZ2_copy_number=c2,DYZ1_DYZ2_ratio=c1/c2 if c2 else None,unclassified_fraction=float(bases[i,5]/bases[i].sum()) if bases[i].sum() else None,mean_informative_windows_by_class={n:float(h/c) if c else None for n,h,c in zip(NAMES,hit_sums[i],counts[i])})
    result=dict(method='SRKmer frequency classification with Y-specific gate; no centromere gate',version=VERSION,recommended_scope='primary_only',parent_sha256=sha(a.parent),centromere_sha256=None,recommended_length_field="Yq12_length_bp",repeat_unit_lengths_bp={"DYZ1":DYZ1_UNIT_BP,"DYZ2":DYZ2_UNIT_BP},sample_depth=a.depth,total_alignment_records=total,missing_sequence_or_quality=missing,frequency_sha256=fh,known_sha256=kh,specific_mask_sha256=sh,specific_metadata_sha256=sha(smp),specific_retained_encoded_entries=int(specific.sum()),frequency_training_excluded=meta.get('exclude_samples'),settings=dict(parent_q=a.parent_q,class_q=a.class_q,specific_q=a.specific_q,min_hits=a.min_hits,min_fraction=a.min_fraction,min_support=a.min_support,log_margin=a.log_margin,smoothing=a.smoothing,centromere_gate_enabled=False,total_excludes_unclassified=True,min_y_specific_windows=a.min_y_specific_windows,min_y_specific_distinct=a.min_y_specific_distinct),all_records=report(0),primary_only=report(1))
    result["classifier_sha256"]=sha(Path(__file__))
    result["frequency_metadata_sha256"]=sha(mp)
    result["read_policy"]={"recommended_excluded_flags":"0x900","retains_duplicate_flagged":True,"retains_qc_failed":True,"retains_unmapped":True,"classifier_mapq_filter":None}
    result.update(extension)
    result["classifier_lock_required"]=a.require_locked_classifier
    result["normalization"]={"method":"AMN750 zero-inclusive arithmetic mean; apparent depth for classified bases, raw mean for marker counts"}
    result["recommended_estimator"]=a.estimator; result["recommended_scope"]="primary_only"
    result["recommended_length_field"]="estimates."+a.estimator+".Yq12_length_bp"
    result["recommended_estimate"]=extension["estimates"][a.estimator]
    result["Yq12_length_bp"]=result["recommended_estimate"]["Yq12_length_bp"] if result["recommended_estimate"] else None
    result["DYZ1_DYZ2_ratio"]=result["recommended_estimate"]["DYZ1_DYZ2_ratio"] if result["recommended_estimate"] else None
    result["status"]="unavailable" if result["recommended_estimate"] is None else ("review_qc" if extension["qc_flags"] else "ok")
    est.amn.write_json(a.out,result)
    print("Saved",a.out,file=sys.stderr)
    profile.update(mode=mode,batch_size=batch_size,workers=a.threads,startup_s=scan_start-start,engine_wall_s=time.perf_counter()-start)
    if os.getenv("SRK_PROFILE")=="1":
        print("SRK_PROFILE "+json.dumps(profile),file=sys.stderr,flush=True)
if __name__=='__main__': main()
