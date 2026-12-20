#!/usr/bin/env python3
import importlib.util, json, hashlib, tempfile, subprocess, sys, random, os
from pathlib import Path
import numpy as np
import estimators as e
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('srk',HERE/'SRKmer-v1.0.py'); srk=importlib.util.module_from_spec(spec); spec.loader.exec_module(srk)
loaded=e.load(); rows=loaded[2];keys=loaded[3];rng=random.Random(42)
# Explicit mixed read policies and reverse complements; no cross-read hits.
rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
seqs=[keys[0],rc(keys[0]),keys[750],keys[751],keys[0],keys[0],keys[0][:12],keys[0][12:],keys[1]+'N'+keys[2],keys[3]]
flags=np.array([0,1024,512,4,256,2048,0,0,0,0],np.int64);off=np.r_[0,np.cumsum([len(s) for s in seqs])];b=np.frombuffer(''.join(seqs).encode(),np.uint8)
from numba import set_num_threads
set_num_threads(2)
obs=srk.count_markers(b,off,flags,e.amn.make_lookup(rows),len(keys),2)
expected,info=e.amn.scan_records((s.encode() for s,f in zip(seqs,flags) if not f&0x900),rows,2)
np.testing.assert_array_equal(obs,expected);print('Marker scanner: exact agreement with AMN reference implementation',flush=True)
# No usable AMN depth must not manufacture lengths.
bp=dict.fromkeys(e.NAMES,0);zero=e.calculate(bp,dict.fromkeys(keys,0),dict(eta_length=127/150),loaded);assert zero['estimates']['hybrid_uncalibrated'] is None and 'zero_depth' in zero['qc_flags'];print('Zero-depth handling: passed',flush=True)
# Construct a small valid classification cache with DYZ1 and DYZ2 reads.
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp); c=p/'cache';c.mkdir(); s1=''.join(rng.choices('ACGT',k=150));s2=''.join(rng.choices('ACGT',k=150));families={}
 def enc(s):
  n=0
  for x in s:n=(n<<2)|'ACGT'.index(x)
  return n
 for i,s in enumerate([s1,s2]):
  for q in (s,rc(s)):
   for j in range(len(q)-23):families[enc(q[j:j+24])]=i
 known=np.array(sorted(families),np.int64);freq=np.zeros((len(known),5),np.uint32)
 for i,k in enumerate(known):freq[i,families[k]]=100
 np.save(c/'known_k24.npy',known);np.save(c/'known_frequency_k24.npy',freq);np.save(c/'Y_specific_mask_k24.npy',np.ones(len(known),bool));sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest();kh=sha(c/'known_k24.npy');fh=sha(c/'known_frequency_k24.npy');sh=sha(c/'Y_specific_mask_k24.npy');(c/'known_frequency_k24.json').write_text(json.dumps(dict(k=24,known_size=len(known),known_sha256=kh,frequency_sha256=fh,family_labels=srk.LABELS,matched_windows=[100000]*5)));(c/'Y_specific_k24.json').write_text(json.dumps(dict(k=24,known_size=len(known),known_sha256=kh,files_sha256={'Y_specific_mask_k24.npy':sh},retained_encoded_entries=len(known))));parent=p/'parent.txt';parent.write_text(s1[:24]+'\n'+s2[:24]+'\n');
 sam=[]
 for j,(s,f) in enumerate([(s1,0),(s2,0),(s1,1024),(s2,512),(s1,256),(s2,2048)]+[(k,4) for k in keys]):
  sam.append(f'r{j}\t{f}\t*\t0\t0\t*\t*\t0\t0\t{s}\t'+('I'*len(s))+'\n')
 opts=['--parent',str(parent),'--cache-dir',str(c),'--threads','2'];env=dict(os.environ,NUMBA_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
 subprocess.run([sys.executable,str(HERE/'SRKmer-v1.0.py'),*opts,'--out',str(p/'engine.json')],input=''.join(sam).encode(),check=True,env=env)
 b=json.loads((p/'engine.json').read_text())
 assert b['recommended_estimate'] is not None
 assert b['primary_only']['class_raw_bp']['DYZ1']==300 and b['primary_only']['class_raw_bp']['DYZ2']==300
 expected,info=e.amn.scan_records((s.encode() for s,f in [(s1,0),(s2,0),(s1,1024),(s2,512),(s1,256),(s2,2048)]+[(k,4) for k in keys] if not f&0x900),rows,2)
 assert b['marker_counts']==dict(zip(keys,map(int,expected))) and b['input_statistics']==info
 print('PASS: raw counts and depth match independent AMN scanner',flush=True)
 # Same primary read population, including reads with flag 1024/512/4.
 import gzip,shutil
 import SRKmer as ui
 pkg=p/'package';shutil.copytree(HERE,pkg,ignore=shutil.ignore_patterns('__pycache__','cache','*.pyc'))
 lock=dict(parent_sha256=sha(parent),known_sha256=kh,frequency_sha256=fh,specific_mask_sha256=sh,specific_metadata_sha256=sha(c/'Y_specific_k24.json'),frequency_metadata_sha256=sha(c/'known_frequency_k24.json'))
 (pkg/'classifier_lock.json').write_text(json.dumps(lock))
 reads=[(fields[9],fields[10]) for row in sam if not int((fields:=row.rstrip('\n').split('\t'))[1])&0x900]
 assert len(reads)%2==0
 r1=p/'R1.fq.gz';r2=p/'R2.fq';single=p/'single.fq.gz'
 with gzip.open(r1,'wt') as f1,r2.open('w') as f2,gzip.open(single,'wt') as fs:
  for i,(s,q) in enumerate(reads):
   rec=f'@r{i//2}/{i%2+1}\n{s}\n+\n{q}\n';(f1 if i%2==0 else f2).write(rec);fs.write(rec)
 for name,paths in [('paired',[r1,r2]),('single',[single])]:
  cmd=[sys.executable,str(pkg/'SRKmer.py'),'--fastq',*map(str,paths),'--out',str(p/(name+'.json')),'--threads','2','--parent',str(parent),'--cache-dir',str(c)]
  if name=='paired':cmd+=['--details']
  subprocess.run(cmd,check=True,env=env)
  simple=json.loads((p/(name+'_finalsize.json')).read_text()); assert simple['estimates']['hybrid']['Yq12_length_bp']==b['recommended_estimate']['Yq12_length_bp']
  assert simple['estimates']['hybrid']['DYZ1_DYZ2_copy_number_ratio']==b['recommended_estimate']['DYZ1_DYZ2_ratio']
  z=json.loads((p/(name+'_fullInfo.json')).read_text())
  for k in ['primary_only','marker_counts','input_statistics','estimates','AMN','qc_flags','recommended_estimate','classifier_sha256']:assert b[k]==z[k],(name,k)
  assert z['all_records']==z['primary_only']; assert simple==ui.summary(z,name)
  assert z['sample']==name and 'details' not in simple
  assert not (p/(name+'.json')).exists()
  print(f'PASS: {name} FASTQ agrees with primary SAM estimates; both reports written',flush=True)
 bad=p/'bad.fq';bad.write_text('@wrong/2\nACGT\n+\nIIII\n')
 try:list(ui.fastq_as_records([r1,bad]));raise AssertionError('Mismatched pair accepted')
 except ValueError as exc:assert 'IDs differ' in str(exc)
 bad.write_text('@r0/2\nACGT\n+\nIIII\n')
 try:list(ui.fastq_as_records([r1,bad]));raise AssertionError('Unequal counts accepted')
 except ValueError as exc:assert 'different numbers' in str(exc)
 for contents in ['@a\nACGT\n+\n','@a\nACGT\n+\nIII\n','@a\nACGT\n+\nI II\n']:
  bad.write_text(contents)
  try:list(ui.fastq_records(bad));raise AssertionError('Bad FASTQ accepted')
  except ValueError:pass
 q=subprocess.run([sys.executable,str(pkg/'SRKmer.py'),'--fastq',str(r1),str(r2),'--out',str(p/'paired.json')],capture_output=True,text=True)
 assert q.returncode!=0 and 'Output already exists' in q.stderr
 assert ui.summary(dict(z,recommended_estimate=None,status='unavailable'),'x')['estimates']['hybrid']['Yq12_length_bp'] is None
 # Check either existing report blocks a run, without touching its partner.
 for suffix in ('_finalsize.json','_fullInfo.json'):
  prefix=p/('collision'+('simple' if suffix=='_finalsize.json' else 'full')); existing=Path(str(prefix)+suffix);existing.write_text('sentinel')
  q=subprocess.run([sys.executable,str(pkg/'SRKmer.py'),'--fastq',str(single),'--out-prefix',str(prefix)],capture_output=True,text=True)
  assert q.returncode!=0 and 'Output already exists' in q.stderr and existing.read_text()=='sentinel'
  other=Path(str(prefix)+('_fullInfo.json' if suffix=='_finalsize.json' else '_finalsize.json'));assert not other.exists()
 assert ui.output_paths(p/'sample.json')==ui.output_paths(p/'sample')==ui.output_paths(p/'sample_finalsize.json')==ui.output_paths(p/'sample_fullInfo.json')
 stage=p/'stage';stage.mkdir();existing=p/'existing.json';existing.write_text('sentinel');new=p/'newfull.json'
 try:ui.publish_pair(stage,existing,new,{},{});raise AssertionError('Collision accepted')
 except FileExistsError:pass
 assert existing.read_text()=='sentinel' and not new.exists()
 print('PASS: malformed input, pair validation, either output collision, rollback, prefix aliases, null report.',flush=True)
