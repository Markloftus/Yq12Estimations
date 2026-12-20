"""Extract complete primary long-read sequences; no coordinate-based estimation."""
import re
import subprocess
import tempfile
from pathlib import Path

CIGAR = re.compile(r'([1-9][0-9]*)([MIDNSHP=X])')
COMPLEMENT = str.maketrans('ACGTRYMKBDHVSWNacgtrymkbdhvswn', 'TGCAYRKMVHDBSWNtgcayrkmvhdbswn')

def detect_format(path, requested='auto'):
    if requested != 'auto': return requested
    s=str(path).lower()
    if s.endswith('.bam'): return 'bam'
    if s.endswith('.cram'): return 'cram'
    if s.endswith(('.fastq.gz','.fq.gz','.fastq','.fq')): return 'fastq'
    raise ValueError('Unknown input suffix; specify --input-format')

def cigar_ops(cigar):
    if cigar=='*': return []
    ops=[(int(n),op) for n,op in CIGAR.findall(cigar)]
    if ''.join(f'{n}{op}' for n,op in ops)!=cigar:
        raise ValueError(f'Invalid CIGAR: {cigar}')
    return ops

def sam_records(lines, stats):
    started=False
    for line in lines:
        if not started and line.startswith('@'):
            continue
        started=True
        f=line.rstrip('\r\n').split('\t')
        if len(f)<11: raise ValueError('Malformed SAM record')
        name,flag,chrom,pos,mapq,cigar,_,_,_,seq,_=f[:11]; flag=int(flag)
        stats['alignment_records']+=1
        if flag & 0x900:
            stats['secondary_or_supplementary_skipped']+=1; continue
        if flag & 1: raise ValueError('Paired-end flag encountered; LRKmer expects unpaired long reads')
        ops=cigar_ops(cigar)
        if seq=='*' or any(op=='H' for _,op in ops):
            raise ValueError(f'Primary record {name} has absent sequence or hard clipping; use original complete reads/FASTQ')
        if ops and sum(n for n,op in ops if op in 'MIS=X')!=len(seq): raise ValueError(f'CIGAR/SEQ length mismatch: {name}')
        if '=' in seq: raise ValueError(f'Primary record {name} uses reference-relative SEQ; complete literal read sequence required')
        stats['primary_records']+=1
        if flag & 4: stats['unmapped_primary']+=1
        else:
            stats['mapped_primary']+=1
        if flag & 0x400: stats['duplicate_flagged_primary']+=1
        if flag & 0x200: stats['qcfail_flagged_primary']+=1
        if flag & 0x10: seq=seq.translate(COMPLEMENT)[::-1]
        yield '@'+name,seq
    if not stats['primary_records']: raise ValueError('No usable primary read records')

def stream_alignment(path, fmt, stats, reference=None, samtools='samtools'):
    cmd=[samtools,'view','-h']
    if reference: cmd+=['-T',str(reference)]
    cmd+=[str(path)]
    with tempfile.TemporaryFile(mode='w+t') as err:
        proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=err,text=True,encoding='ascii')
        try:
            try:
                yield from sam_records(proc.stdout,stats)
            except ValueError as exc:
                # If decoder exited before yielding any records, expose its error.
                if proc.poll() not in (None,0):
                    err.seek(0)
                    raise RuntimeError(f'samtools view failed ({proc.returncode}): {err.read()[-4000:]}') from exc
                raise
            status=proc.wait()
            if status:
                err.seek(0); raise RuntimeError(f'samtools view failed ({status}): {err.read()[-4000:]}')
        finally:
            proc.stdout.close()
            if proc.poll() is None: proc.terminate(); proc.wait()
