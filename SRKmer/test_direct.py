#!/usr/bin/env python3
import argparse, importlib.util, io, json, os, random, subprocess, sys, tempfile
from pathlib import Path
from types import SimpleNamespace
import pysam

def main():
    p=argparse.ArgumentParser()
    p.add_argument('package',type=Path)
    p.add_argument('--samtools')
    p.add_argument('--engine',action='store_true',help='Also compare complete engine reports using the production libraries')
    a=p.parse_args()
    pkg=a.package.resolve()
    sys.path.insert(0,str(pkg))
    spec=importlib.util.spec_from_file_location('srk_ui',pkg/'SRKmer.py')
    ui=importlib.util.module_from_spec(spec);spec.loader.exec_module(ui)
    rng=random.Random(42)
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp); ref=root/'ref.fa'
        reference=''.join(rng.choices('ACGT',k=5000))
        ref.write_text('>chrTest\n'+reference+'\n')
        pysam.faidx(str(ref))
        header=pysam.AlignmentHeader.from_dict({'HD':{'VN':'1.6','SO':'unsorted'},'SQ':[{'SN':'chrTest','LN':len(reference)}]})
        recs=[]
        cases=[(0,reference[:150],False),(16,reference[150:300],False),
               (256,reference[300:450],False),(2048,reference[450:600],False),
               (1024,reference[600:750],False),(512,reference[750:900],False),
               (0,reference[900:1050],True),(4,'ACGTNRY'*20,False),(4,'ACGT'*30,True),(4,None,True)]
        if a.engine:
            from estimators import load
            keys=load()[3]
            cases += [(4,k,False) for k in keys]
        for i,(flag,seq,missing_q) in enumerate(cases):
            r=pysam.AlignedSegment(header)
            r.query_name=f'read{i}';r.flag=flag
            if not flag&4:
                r.reference_id=0;r.reference_start=i*150;r.mapping_quality=37
                r.cigarstring=f'{len(seq)}M' if i!=1 else '5S145M'
            else:
                r.reference_id=-1;r.reference_start=-1;r.mapping_quality=0
            if seq is not None:
                r.query_sequence=seq
                if not missing_q:r.query_qualities=[0 if j%11==0 else 93 if j%13==0 else 40 for j in range(len(seq))]
            recs.append(r)
        for suffix,mode in [('bam','wb'),('cram','wc')]:
            path=root/f'fixture.{suffix}'
            opts={'header':header}
            if suffix=='cram':opts['reference_filename']=str(ref)
            with pysam.AlignmentFile(str(path),mode,**opts) as f:
                for r in recs:f.write(r)
            command=['-T',str(ref),str(path)] if suffix=='cram' else [str(path)]
            sam=(subprocess.check_output([a.samtools,'view',*command]) if a.samtools else pysam.samtools.view(*command).encode('ascii'))
            expected=[]
            for line in sam.splitlines():
                if line.startswith(b'@'):continue
                f=line.split(b'\t');expected.append((int(f[1]),None if f[9]==b'*' else f[9],None if f[10]==b'*' else f[10]))
            readargs={'reference_filename':str(ref)} if suffix=='cram' else {}
            with pysam.AlignmentFile(str(path),'rc' if suffix=='cram' else 'rb',threads=2,check_sq=False,require_index=False,**readargs) as f:
                observed=list(ui.direct_records(f))
            assert observed==expected,(suffix,[(i,x,y) for i,(x,y) in enumerate(zip(observed,expected)) if x!=y][:3])
            assert len(observed)==len(recs)
            assert not Path(str(path)+('.bai' if suffix=='bam' else '.crai')).exists()
            print(f'PASS: {suffix.upper()} direct records equal SAM records ({len(recs)} records)',flush=True)
            if a.engine:
                args=SimpleNamespace(parent=pkg/'yq12_CombinedUnion_1.0.txt',cache_dir=pkg/'cache',estimator='hybrid_optimized',benchmark_holdout='full')
                samout=root/f'{suffix}_sam.json';directout=root/f'{suffix}_direct.json'
                ui.run_engine(args,samout,io.BytesIO(sam),2)
                with pysam.AlignmentFile(str(path),'rc' if suffix=='cram' else 'rb',threads=2,check_sq=False,require_index=False,**readargs) as f:
                    ui.run_engine(args,directout,None,2,records=ui.direct_records(f))
                x=json.loads(samout.read_text());y=json.loads(directout.read_text())
                assert x==y,suffix
                assert len(x['marker_counts'])==1840
                assert x['total_alignment_records']==len(recs)
                print(f'PASS: {suffix.upper()} complete analytical output, all 1840 markers and record statistics identical',flush=True)
if __name__=='__main__':main()
