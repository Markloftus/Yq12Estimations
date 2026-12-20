"""Compare original and screened kernels on mixed synthetic reads using actual release marker panels."""
import importlib.util, pathlib, sys, numpy as np
from numba import set_num_threads
pkg=pathlib.Path(sys.argv[1]).resolve();sys.path.insert(0,str(pkg));spec=importlib.util.spec_from_file_location('srk',pkg/'SRKmer-v1.0.py');s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
set_num_threads(2); rng=np.random.default_rng(42); loaded=s.est.load(); keys=loaded[3]; lookup=s.est.amn.make_lookup(loaded[2]);screen=s.make_screen(lookup,18)
reads=[bytes(rng.choice(np.frombuffer(b'ACGTNacgt',np.uint8),size=int(rng.integers(20,200)))) for _ in range(500)]
reads += [k.encode() for k in keys] + [k.encode().translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1] for k in keys]
flags=rng.choice(np.array([0,4,256,2048,1024,512],np.int64),len(reads));offset=np.r_[0,np.cumsum([len(r) for r in reads])];seq=np.frombuffer(b''.join(reads),np.uint8)
np.testing.assert_array_equal(s.count_markers(seq,offset,flags,lookup,len(keys),2),s.count_markers_screened(seq,offset,flags,lookup,len(keys),2,screen))
# Construct candidate and noncandidate reads with mixed qualities and orientations.
known=np.load(pkg/'cache/known_k24.npy'); parent=s.load_codes(pkg/'yq12_CombinedUnion_1.0.txt'); idx,gate=s.build_lookup(known,parent); gate_screen=s.make_screen(gate,24)
# Verify all true parent and marker keys are in their screens.
from numba import njit
@njit
def all_present(d,t):
    for k in d:
        if not s.maybe_present(k,t):return False
    return True
assert all_present(gate,gate_screen) and all_present(lookup,screen)
# Actual production libraries, including true parent hits, and randomized background.
def decode(c):return ''.join('ACGT'[(int(c)>>(2*i))&3] for i in range(23,-1,-1)).encode()
reads += [decode(c)*6 for c in parent[rng.integers(0,len(parent),1000)]]
off=np.r_[0,np.cumsum([len(r) for r in reads])];sb=np.frombuffer(b''.join(reads),np.uint8);qb=rng.choice(np.array([33,42,43,52,53,73],np.uint8),len(sb),p=[.01,.01,.01,.01,.01,.95]); qb[off[-1000]:]=73
# Deterministic test scores, actual key and specificity membership.
logs=np.zeros((len(known),5),np.float32);logs[:,0]=1;train=np.ones(len(known),np.uint8);specific=np.load(pkg/'cache/Y_specific_mask_k24.npy')
args=(sb,qb,off,idx,gate,logs,train,20,10,20,20,.1,.7,.05,specific,5,2)
for a,b in zip(s.scan_batch(*args),s.scan_batch_screened(*args,gate_screen)):np.testing.assert_array_equal(a,b)
print('PASS: exact marker counts, all true screen keys, labels, hit counts and specificity decisions')
