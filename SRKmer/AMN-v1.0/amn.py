#!/usr/bin/env python3
"""AMN 1.0: exact canonical 24-mer normalization, independent of repeat classification."""
import argparse, csv, gzip, hashlib, json, math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from numba import njit, types
from numba.typed import Dict

VERSION='1.0'
HERE=Path(__file__).resolve().parent
PANEL=HERE/'AMN750.tsv'
PANEL_SHA='97e2fdc9d58bcf62634c6e1a46ef37552a0f561d3667c358101368a4060d3f6c'
K=24; MASK=(1<<48)-1
BASE=np.full(256,255,np.uint8)
for i,c in enumerate(b'ACGT'): BASE[c]=i; BASE[c+32]=i

def canonical(s):
    s=s.upper()
    if len(s)!=K or any(x not in 'ACGT' for x in s): raise ValueError('Invalid marker')
    return min(s,s.translate(str.maketrans('ACGT','TGCA'))[::-1])

def encode(s):
    v=0
    for x in canonical(s): v=(v<<2)|'ACGT'.index(x)
    return v

def load_panel():
    if hashlib.sha256(PANEL.read_bytes()).hexdigest()!=PANEL_SHA: raise ValueError('AMN-750 panel checksum mismatch')
    with PANEL.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
    if len(rows)!=750 or len({encode(r['kmer']) for r in rows})!=750: raise ValueError('Invalid panel')
    return rows

def make_lookup(rows):
    lookup=Dict.empty(key_type=types.int64,value_type=types.int64)
    for i,r in enumerate(rows): lookup[encode(r['kmer'])]=i
    return lookup

@njit(nogil=True)
def scan_chunk(seq,lookup,n):
    counts=np.zeros(n,np.int64); f=np.int64(0); r=np.int64(0); valid=0
    for b in seq:
        v=BASE[b]
        if v>3: f=0;r=0;valid=0;continue
        f=((f<<2)|np.int64(v))&MASK; r=(r>>2)|(np.int64(3-v)<<46);valid+=1
        if valid>=K:
            code=min(f,r)
            if code in lookup: counts[lookup[code]]+=1
    return counts

@njit(nogil=True)
def reference_positions(seq,lookup,n):
    counts=np.zeros(n,np.int64); pos=np.full(n,-1,np.int64); f=np.int64(0); r=np.int64(0); valid=0
    for i in range(len(seq)):
        v=BASE[seq[i]]
        if v>3: f=0;r=0;valid=0;continue
        f=((f<<2)|np.int64(v))&MASK;r=(r>>2)|(np.int64(3-v)<<46);valid+=1
        if valid>=K:
            code=min(f,r)
            if code in lookup:
                j=lookup[code];counts[j]+=1;pos[j]=i-K+1
    return counts,pos

def fastq_records(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rb') as f:
        i=0
        while True:
            h=f.readline()
            if not h: break
            i+=1;s=f.readline().rstrip(b'\r\n');sep=f.readline();q=f.readline().rstrip(b'\r\n')
            if not h.startswith(b'@') or not sep.startswith(b'+') or not s or len(s)!=len(q): raise ValueError(f'Malformed four-line FASTQ record {i}')
            yield s

def sam_records(stream):
    """Read primary records, including duplicate-marked, QC-failed and unmapped reads."""
    for line in stream:
        if line.startswith(b'@'): continue
        f=line.rstrip(b'\r\n').split(b'\t',11)
        if len(f)<11: raise ValueError('Invalid SAM record')
        if int(f[1]) & 0x900: continue
        s,q=f[9:11]
        if s==b'*' or q==b'*': continue
        if not s or len(s)!=len(q): raise ValueError('Invalid SAM sequence/quality')
        yield s

def scan_records(records,rows=None,threads=4,chunk_bytes=4_000_000):
    """Reusable API: iterable of exactly the sequence records entering the classifier."""
    if rows is None: rows=load_panel()
    if threads<1 or chunk_bytes<1: raise ValueError('Invalid worker settings')
    lookup=make_lookup(rows);scan_chunk(np.frombuffer(b'ACGT',dtype=np.uint8),lookup,len(rows))
    total=np.zeros(len(rows),np.int64); n=bases=windows=0;buf=bytearray();pending=[]
    def work(b): return scan_chunk(np.frombuffer(b,dtype=np.uint8),lookup,len(rows))
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for seq in records:
            if not isinstance(seq,bytes) or not seq: raise ValueError('Expected nonempty sequence bytes')
            n+=1;bases+=len(seq);windows+=max(len(seq)-K+1,0);buf.extend(seq);buf.append(0)
            if len(buf)>=chunk_bytes:
                pending.append(pool.submit(work,bytes(buf)));buf.clear()
                if len(pending)>=2*threads:total+=pending.pop(0).result()
        if buf:pending.append(pool.submit(work,bytes(buf)))
        for job in pending:total+=job.result()
    if not bases or not windows:raise ValueError('No eligible sequence windows')
    return total,dict(records=n,bases=bases,possible_24mer_windows=windows,eta_length=windows/bases)

def qc(counts,rows):
    c=np.asarray(counts); mean=float(c.mean());zero=float((c==0).mean());expected=math.exp(-mean)
    blocks=np.array([int(r['seed_position0'])//1_000_000 for r in rows]); groups=[]
    for b in np.unique(blocks):
        a=c[blocks==b];groups.append(dict(seed_block_start=int(b)*1_000_000,n_markers=len(a),raw_mean=float(a.mean()),zero_fraction=float((a==0).mean())))
    eligible=[r['raw_mean'] for r in groups if r['n_markers']>=5];anchor=float(np.median(eligible)) if eligible else None
    for r in groups:
        r['relative_depth']=r['raw_mean']/anchor if anchor and anchor>0 else None
        r['depleted_exploratory']=bool(r['n_markers']>=5 and anchor is not None and anchor>=5 and r['relative_depth']<.25)
    flags=[]
    if mean==0:flags.append('zero_depth')
    if mean<1:flags.append('low_depth_exploratory')
    if zero>.05 and zero-expected>.05:flags.append('excess_dropout_exploratory')
    if any(r['depleted_exploratory'] for r in groups):flags.append('regional_depletion_exploratory')
    return dict(flags=flags,zero_fraction=zero,poisson_zero_expected=expected,excess_zero_fraction=zero-expected,seed_block_anchor=anchor,blocks=groups)

def estimate(counts,eta_length,eta_exact=None,rows=None):
    if rows is None:rows=load_panel()
    if not math.isfinite(eta_length) or not 0<eta_length<=1 or (eta_exact is not None and (not math.isfinite(eta_exact) or not 0<eta_exact<=1)):raise ValueError('Invalid efficiency')
    c=np.asarray(counts)
    if c.shape!=(750,) or not np.isfinite(c).all() or (c<0).any() or (c!=np.floor(c)).any():raise ValueError('Expected 750 nonnegative integer counts')
    s=np.sort(c);t=len(s)//10;mean=float(s.mean());trim=float(s[t:-t].mean())
    def adjusted(x,e=1): return x/eta_length/e if x>0 else None
    return dict(raw_mean=mean,raw_trimmed_mean=trim,raw_median=float(np.median(s)),apparent_mean=adjusted(mean),apparent_trimmed_mean=adjusted(trim),physical_mean=adjusted(mean,eta_exact) if eta_exact is not None else None,physical_trimmed_mean=adjusted(trim,eta_exact) if eta_exact is not None else None,eta_length=eta_length,eta_exact=eta_exact,primary_depth_field='physical_mean' if eta_exact is not None else 'apparent_mean',qc=qc(c,rows))

def rescale(raw_bp,depth):
    """A common denominator cannot change the DYZ1:DYZ2 ratio."""
    if depth is None or not math.isfinite(depth) or depth<=0:return None
    if any(not math.isfinite(v) or v<0 for v in raw_bp.values()):raise ValueError('Invalid raw bases')
    return {k:v/depth for k,v in raw_bp.items()}


def write_json(path,j):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w',dir=path.parent,delete=False) as f:
        tmp=Path(f.name)
        try:json.dump(j,f,indent=2,allow_nan=False);f.write('\n')
        except BaseException:tmp.unlink(missing_ok=True);raise
    try:os.link(tmp,path)
    finally:tmp.unlink(missing_ok=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group(required=True);g.add_argument('--fastq');g.add_argument('--alignment',help='BAM/CRAM/SAM, entire file')
    p.add_argument('--reference');p.add_argument('--threads',type=int,default=4);p.add_argument('--eta-exact',type=float);p.add_argument('--run');p.add_argument('--out',required=True);a=p.parse_args();rows=load_panel()
    if Path(a.out).exists():raise FileExistsError(a.out)
    if a.fastq:
        counts,info=scan_records(fastq_records(a.fastq),rows,a.threads);policy='all FASTQ records; no quality filtering';source=str(Path(a.fastq).resolve());run=a.run or Path(a.fastq).name
    elif a.alignment:
        cmd=['samtools','view','-@',str(max(a.threads-1,0)),'-F','0x900']
        if a.reference:cmd+=['-T',a.reference]
        cmd+=[a.alignment];proc=subprocess.Popen(cmd,stdout=subprocess.PIPE)
        try:counts,info=scan_records(sam_records(proc.stdout),rows,a.threads)
        except BaseException:proc.kill();proc.wait();raise
        if proc.wait():raise RuntimeError('samtools failed')
        policy='primary SAM records; include duplicates, QC-failed, unmapped; require sequence and quality; no MAPQ filter';source=str(Path(a.alignment).resolve());run=a.run or Path(a.alignment).name
    out=dict(version=VERSION,run=run,input=source,read_policy=policy,panel='AMN-750',panel_sha256=PANEL_SHA,n_markers=750,counts=counts.tolist(),input_statistics=info,depth=estimate(counts,info['eta_length'],a.eta_exact,rows))
    write_json(a.out,out); print(json.dumps({k:v for k,v in out['depth'].items() if k!='qc'},indent=2)); print('Saved',a.out)
if __name__=='__main__':main()
