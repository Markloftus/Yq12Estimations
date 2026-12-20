import input_backends

from collections import deque
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
import sqlite3
import hashlib
import math
import warnings
import tempfile
from collections import Counter
import pandas as pd
import os
import json
import numpy as np
from pathlib import Path
from numba.typed import Dict as NDict
from numba import njit, types
import argparse as ap
import estimators as estimation
from fast_screen import build_screens, scan_windows_screened
import alignment_input as ai
from contextlib import closing


def parse_args():
    parser = ap.ArgumentParser(
        description=(
            "LRKmer v1.0: estimate Yq12 read content from FASTQ, BAM or CRAM using "
            "precomputed 24-mer lookup tables."
        )
    )
    parser.add_argument("--version", action="version", version="LRKmer 1.0")
    parser.add_argument(
        "-i", "--input", required=True,
        help="FASTQ (.fastq[.gz], .fq[.gz]), BAM or CRAM.",
    )
    parser.add_argument('--input-format', choices=['auto','fastq','bam','cram'], default='auto')
    parser.add_argument('--reference', help='Original reference FASTA for CRAM decoding (only for decoding, if needed)')
    parser.add_argument('--samtools', default='samtools', help='samtools executable for BAM/CRAM input')
    parser.add_argument(
        "-o", "--out", dest="output", required=True,
        help="Output path or stem. JSON is written by default; use --csv for per-read CSV output.",
    )
    parser.add_argument('--cache-dir', default=str(Path(__file__).resolve().parent/'cache'), help='Directory containing the seven validated classifier files.')
    scan = parser.add_mutually_exclusive_group()
    scan.add_argument("--fast-screen", dest="fast_screen", action="store_true", help="Enable lossless bitset screening (default).")
    scan.add_argument("--no-fast-screen", dest="fast_screen", action="store_false", help="Use the original exact lookup scanner for comparison.")
    parser.set_defaults(fast_screen=True)
    parser.add_argument('--fastq-backend', choices=['auto','gzip','isal','isal_threaded'], default='auto', help='Compressed FASTQ reader; auto prefers threaded ISA-L if installed, otherwise gzip. Uncompressed FASTQ uses the original text reader.')
    parser.add_argument('--details', action='store_true', help='Include raw counts, full QC, classification and provenance in the same JSON (for pooling/reanalysis).')
    parser.add_argument('--no-satellite-correction', action='store_true', help='Skip exploratory corrections (e.g. Y-only input).')
    parser.add_argument(
        "-k", "--kmer-size", type=int, default=24,
        help="K-mer length used by the lookup files (default: 24).",
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=None,
        help="Classification workers (default: up to 8, reserving CPU capacity for input and the main process).",
    )
    parser.add_argument(
        "--temp-dir", default=None,
        help="Parent directory for an automatically cleaned temporary SQLite database "
             "(default: system temporary directory). Use fast local storage if available.",
    )
    parser.add_argument(
        "--batch-size", type=int, default=512,
        help="Reads per worker task (default: 512). Smaller uses less memory; "
             "larger may reduce task scheduling overhead.",
    )
    parser.add_argument('--class-cache', default=None,
                        help='Aligned uint8 repeat-family mask array; default cache-dir/known_class_k24.npy')
    parser.add_argument('--class-meta', default=None,
                        help='Classification cache metadata JSON; default same stem as class cache')
    parser.add_argument('--window-size', type=int, default=500)
    parser.add_argument('--step-size', type=int, default=50)
    parser.add_argument('--frequency-cache', default=None, help='Aligned uint32 count matrix; default cache-dir/known_frequency_k24.npy')
    parser.add_argument('--frequency-meta', default=None, help='Frequency metadata JSON; default same stem as frequency cache')
    parser.add_argument('--log-margin', type=float, default=0.05, help='Minimum mean log-score gap per informative k-mer')
    parser.add_argument('--smoothing', type=float, default=0.01, help='Mixture with pooled equal-family background')
    parser.add_argument('--min-support', type=float, default=0.70)
    parser.add_argument('--min-informative', type=int, default=20,
                        help='Minimum annotated k-mer windows in local context')
    parser.add_argument('--min-informative-fraction', type=float, default=0.10,
                        help='Minimum fraction of possible local windows with a family annotation')
    parser.add_argument('--dyz1-unit-length', type=float, default=3478.92,
                        help='DYZ1 unit length (bp) used for copy-number estimation')
    parser.add_argument('--dyz2-unit-length', type=float, default=2405.61,
                        help='DYZ2 unit length (bp) used for copy-number estimation')
    parser.add_argument('--cutoffs', nargs='+', type=float, default=[0.6],
                        help='Proportion cutoffs for JSON summaries (default: 0.6). The smallest cutoff also gates repeat-family classification.')
    parser.add_argument('--y-specific-mask', '--Y-specific-mask', default=None,
                        help='Boolean retention mask aligned to known_k24.npy (True = retain).')
    parser.add_argument('--y-specific-meta', default=None,
                        help='Mask metadata; default Y_specific_k24.json next to mask.')
    parser.add_argument('--min-y-specific-hits', '--min-Y-specific-hits', type=int, default=20)
    parser.add_argument('--min-y-specific-proportion', '--min-Y-specific-proportion', type=float, default=0.01)
    parser.add_argument('--min-y-specific-fraction', '--min-Y-specific-fraction', type=float, default=0.05)
    parser.add_argument('--min-y-specific-distinct', type=int, default=5,
                        help='Minimum distinct canonical specific 24-mers per read.')
    parser.add_argument('--calibrate-specificity', action='store_true',
                        help='Classify all original candidates once and report a grid of specificity gates, including no gate; primary estimates still use the configured gate.')
    parser.add_argument('--summary-json', default=None)
    output_mode = parser.add_mutually_exclusive_group()
    output_mode.add_argument('--csv', action='store_true', help='Write the full per-read CSV in addition to the JSON summary.')
    output_mode.add_argument('--summary-only', action='store_true', help='Do not write a per-read CSV (default).')
    output_mode.add_argument('--eligible-only-csv', action='store_true',
                        help='Write only reads meeting the smallest requested cutoff to the CSV.')
    parser.add_argument('--sample', default=None)
    parser.add_argument('--weighted-model', default='full', help='Use full in production; holdout_<major haplogroup> for validation.')
    args = parser.parse_args()
    args.summary_only = not (args.csv or args.eligible_only_csv)
    if args.calibrate_specificity: args.details = True
    return args


def require_file(path_value, label):
    path = Path(path_value).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"{label} was not found: {path}")
    return path


def load_json(path):
    with path.open("r") as handle:
        return json.load(handle)

FAMILY_BITS = {"DYZ1_Yq": 1, "DYZ2_Con": 2, "DYZ18_Yq": 4,
               "Yqhet_2k7bp": 8, "Yqhet_3k1bp": 16}
FAMILIES = ("DYZ1", "DYZ2", "DYZ18", "Yqhet_2k7bp", "Yqhet_3k1bp", "Unclassified")
BP_COLS = [name + "_bp" for name in FAMILIES]
def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def load_kmer_cache(k: int, cache_dir: str, class_path, meta_path, freq_path, freq_meta_path, smoothing, specific_path, specific_meta_path):
    """Load lookup arrays and initialize k-mer dictionaries."""
    global K_VALUE, K_MASK, KNOWN_D, TRAIN_MASKS, LOGP, Y_SPECIFIC, CANONICAL_CODES

    known_arr = np.load(os.path.join(cache_dir, f"known_k{k}.npy"), mmap_mode="r")

    classes = np.load(class_path, mmap_mode='r', allow_pickle=False)
    meta = load_json(Path(meta_path))
    if (known_arr.ndim != 1 or known_arr.dtype != np.int64 or
            classes.shape != known_arr.shape or classes.dtype != np.uint8 or
            np.any(classes > 31) or np.any(known_arr[1:] <= known_arr[:-1])):
        raise ValueError('Invalid or misaligned known/class cache arrays')
    if (meta.get('k') != k or meta.get('known_size') != known_arr.size or
            meta.get('family_bits') != FAMILY_BITS or
            meta.get('known_sha256') != sha256_file(Path(cache_dir) / f'known_k{k}.npy')):
        raise ValueError('Classification metadata does not match known cache or family encoding')
    if 'combination_counts' in meta:
        expected = [meta['combination_counts'].get(str(i), 0) for i in range(32)]
        if not np.array_equal(np.bincount(classes, minlength=32), expected):
            raise ValueError('Classification cache counts do not match metadata')
    sm = load_json(specific_meta_path)
    Y_SPECIFIC = np.load(specific_path, allow_pickle=False)
    if (Y_SPECIFIC.dtype != np.bool_ or Y_SPECIFIC.shape != known_arr.shape or
            sm.get('k') != k or sm.get('known_size') != known_arr.size or
            sm.get('known_sha256') != meta['known_sha256'] or
            sm.get('files_sha256', {}).get('Y_specific_mask_k24.npy') != sha256_file(specific_path) or
            sm.get('retained_encoded_entries') != int(Y_SPECIFIC.sum())):
        raise ValueError('Specificity mask shape, dtype, count or checksum does not match the original known cache')
    if not Y_SPECIFIC.any():
        raise ValueError('Specificity mask retains no markers')
    CANONICAL_CODES = canonical_codes(known_arr, k)
    # A canonical marker must have the same eligibility in either encoded orientation.
    if np.intersect1d(CANONICAL_CODES[Y_SPECIFIC], CANONICAL_CODES[~Y_SPECIFIC]).size:
        raise ValueError('Specificity mask is inconsistent across reverse-complement pairs')
    if meta.get('pilot'):
        warnings.warn('Classification cache was generated from a pilot subset of assemblies')
    K_VALUE = int(k)
    K_MASK  = (1 << (2*k)) - 1

    frequency = np.load(freq_path, mmap_mode='r', allow_pickle=False)
    fm = load_json(Path(freq_meta_path))
    if (frequency.shape != (known_arr.size, 5) or frequency.dtype != np.uint32 or
        fm.get('k') != k or fm.get('known_size') != known_arr.size or
        fm.get('family_labels') != list(FAMILY_BITS) or
        fm.get('known_sha256') != meta['known_sha256'] or
        fm.get('frequency_sha256') != sha256_file(freq_path)):
        raise ValueError('Frequency cache shape, checksum or metadata mismatch')
    matched = np.asarray(fm['matched_windows'], dtype=np.float64)
    if matched.shape != (5,) or not np.all(np.isfinite(matched) & (matched > 0)):
        raise ValueError('Invalid frequency normalization denominators')
    if known_arr.size >= np.iinfo(np.int32).max:
        raise ValueError('Too many known k-mers for int32 indices')
    TRAIN_MASKS = np.zeros(known_arr.size, dtype=np.uint8)
    LOGP = np.zeros((known_arr.size, 5), dtype=np.float32)
    # Compute smoothed log frequencies in chunks to limit memory use.
    for lo in range(0, known_arr.size, 250000):
        hi = min(lo+250000, known_arr.size)
        freq = frequency[lo:hi]
        for j in range(5):
            TRAIN_MASKS[lo:hi] |= (freq[:,j]>0).astype(np.uint8) * np.uint8(1<<j)
        prob = freq.astype(np.float64)/matched
        background = prob.mean(axis=1)
        prob *= 1-smoothing
        prob += smoothing*background[:,None]
        np.log(prob, out=LOGP[lo:hi], where=prob>0)
    # Populate lookup dictionaries in compiled code.
    # -1 is reserved for a miss; valid encoded canonical k-mers are nonnegative.
    KNOWN_D = NDict.empty(key_type=types.int64, value_type=types.int32)
    _populate_lookups(known_arr, KNOWN_D)

@njit(cache=True, nogil=True)
def _populate_lookups(known_arr, known_d):
    for i in range(known_arr.size):
        known_d[known_arr[i]] = np.int32(i)


@njit(cache=True, nogil=True)
def canonical_codes(codes, k):
    result = np.empty(codes.size, dtype=np.int64)
    for i in range(codes.size):
        v = codes[i]
        rev = 0
        for j in range(k):
            rev = (rev << 2) | (3 - (v & 3))
            v >>= 2
        result[i] = min(codes[i], rev)
    return result


@njit(cache=True, nogil=True)
def distinct_specific(indices, specific_mask, canonical):
    values = np.empty(indices.size, dtype=np.int64)
    n = 0
    for ix in indices:
        if ix >= 0 and specific_mask[ix]:
            values[n] = canonical[ix]
            n += 1
    return np.unique(values[:n]).size


# Fast byte->base map as a NumPy array
_B2I_ARR = np.full(256, -1, dtype=np.int8)
for c,v in [(b'A',0),(b'C',1),(b'G',2),(b'T',3),
            (b'a',0),(b'c',1),(b'g',2),(b't',3)]:
    _B2I_ARR[c[0]] = v

@njit(cache=True, nogil=True, fastmath=True)
def _scan_windows(bs, k, mask, b2i, known_d, specific_mask, marker_lookup, marker_counts):
    code = 0
    ok = 0
    hit = 0
    specific_hits = 0
    for i in range(bs.size):
        b = b2i[bs[i]]
        if b < 0:
            ok = 0
        else:
            code = ((code << 2) & mask) | b
            if ok < k:
                ok += 1
        if ok >= k:
            # AMN, weighted Yq12 and satellite markers: all reads, before gating.
            if code in marker_lookup:
                marker_counts[marker_lookup[code]] += 1
            if code in known_d:
                hit += 1
                if specific_mask[known_d[code]]:
                    specific_hits += 1
    return hit, specific_hits


@njit(cache=True, nogil=True, fastmath=True)
def _scan_positions(bs, k, mask, b2i, known_d):
    """Recover positional Yq12 k-mer indices without counting markers again."""
    n = bs.size
    if n < k:
        return np.empty(0, dtype=np.int32)
    indices = np.full(n-k+1, -1, dtype=np.int32)
    code = 0
    ok = 0
    for i in range(n):
        b = b2i[bs[i]]
        if b < 0:
            ok = 0
        else:
            code = ((code << 2) & mask) | b
            if ok < k:
                ok += 1
        if i >= k-1 and ok >= k:
            if code in known_d:
                indices[i-k+1] = known_d[code]
    return indices

@njit(cache=True, nogil=True)
def segment_read(indices, n, k, window, step, min_support, min_hits, min_fraction, margin, train_masks, logp):
    """Classify nonoverlapping read segments using rolling frequency scores."""
    lengths = np.zeros(6, dtype=np.int64)
    if indices.size == 0:
        lengths[5] = n
        return lengths
    scores = np.zeros(5, dtype=np.float64)
    compat = np.zeros(5, dtype=np.int64)
    left = right = informative = 0
    bins = (n + step - 1) // step
    for j in range(bins):
        start = j*n//bins
        end = (j+1)*n//bins
        center2 = start+end-1
        lo = max(0, (center2-window+1-(k-1)+1)//2)
        hi = max(lo, min(indices.size,(center2+window-1-(k-1))//2+1))
        while right < hi:
            ix = indices[right]
            if ix >= 0 and train_masks[ix] != 0:
                informative += 1
                for f in range(5):
                    scores[f] += logp[ix,f]
                    if train_masks[ix] & (1<<f): compat[f] += 1
            right += 1
        while left < lo:
            ix = indices[left]
            if ix >= 0 and train_masks[ix] != 0:
                informative -= 1
                for f in range(5):
                    scores[f] -= logp[ix,f]
                    if train_masks[ix] & (1<<f): compat[f] -= 1
            left += 1
        winner = 5
        if informative >= min_hits and informative >= min_fraction*(hi-lo):
            best = 0
            for f in range(1,5):
                if scores[f] > scores[best]: best = f
            second = -np.inf
            for f in range(5):
                if f != best and scores[f] > second: second = scores[f]
            if (scores[best] > second and scores[best]-second >= margin*informative
                    and compat[best] >= min_support*informative):
                bin_lo = max(0,(2*start-(k-1)+1)//2)
                bin_hi = min(indices.size,(2*end-1-(k-1))//2+1)
                for pos in range(bin_lo,bin_hi):
                    ix = indices[pos]
                    if ix >= 0 and train_masks[ix] & (1<<best):
                        winner = best
                        break
        lengths[winner] += end-start
    return lengths


SPEC_COLS = ['Yq12_hits', 'Y_specific_hits', 'Y_specific_proportion',
             'Y_specific_fraction', 'Y_specific_distinct', 'specificity_pass',
             'classification_attempted']


def passes_gate(hits, proportion, fraction, distinct, gate):
    return (hits >= gate['min_hits'] and proportion >= gate['min_proportion']
            and fraction >= gate['min_fraction'] and distinct >= gate['min_distinct'])


FAST_SCREENS = None


def process_read(header, seq, marker_counts):
    n = len(seq)
    if n < K_VALUE:
        return header, 0.0, n, (0,0,0,0,0,n), (0,0,0.0,0.0,-1,0,0)
    bs = np.frombuffer(seq if isinstance(seq, bytes) else seq.encode('ascii'), dtype=np.uint8)
    if FAST_SCREENS is None:
        hit, specific_hits = _scan_windows(
            bs, K_VALUE, K_MASK, _B2I_ARR, KNOWN_D, Y_SPECIFIC, MARKER_LOOKUP, marker_counts)
    else:
        hit, specific_hits = scan_windows_screened(
            bs, K_VALUE, K_MASK, _B2I_ARR, KNOWN_D, Y_SPECIFIC, MARKER_LOOKUP, marker_counts, *FAST_SCREENS)
    possible = n - K_VALUE + 1
    proportion = hit / possible
    specific_prop = specific_hits / possible
    specific_fraction = specific_hits / hit if hit else 0.0
    distinct = -1  # Distinct marker count is unavailable below the candidate threshold.
    accepted = attempted = False
    lengths = (0,0,0,0,0,n)
    if hit and proportion >= MIN_CLASSIFY_PROPORTION:
        indices = _scan_positions(bs, K_VALUE, K_MASK, _B2I_ARR, KNOWN_D)
        distinct = int(distinct_specific(indices, Y_SPECIFIC, CANONICAL_CODES))
        accepted = passes_gate(specific_hits, specific_prop, specific_fraction, distinct, SPEC_GATE)
        attempted = accepted or CALIBRATE
        if attempted:
            lengths = tuple(int(v) for v in segment_read(indices, n, K_VALUE, *SEG_PARAMS, TRAIN_MASKS, LOGP))
    metrics = (hit, specific_hits, specific_prop, specific_fraction, distinct, int(accepted), int(attempted))
    return header, proportion, n, lengths, metrics


def stream_fastq(path, backend='gzip'):
    if backend in ('gzip', 'plain'):
        yield from input_backends.stream_fastq(path, 'gzip', 'text')
    else:
        yield from input_backends.stream_fastq(path, backend, 'binary', 1, 1048576)


def available_cpus():
    """Respect scheduler allocation and process affinity when choosing worker count."""
    try:
        budget = len(os.sched_getaffinity(0))
    except AttributeError:
        budget = os.cpu_count() or 1
    try:
        slurm = int(os.environ.get('SLURM_CPUS_PER_TASK', '0'))
        if slurm > 0:
            budget = min(budget, slurm)
    except ValueError:
        pass
    return max(1, budget)


def _process_read_batch(reads):
    """Process a batch of reads."""
    counts = np.zeros(MARKER_N, dtype=np.int64)
    results = [process_read(*read, counts) for read in reads]
    return results, counts


def _make_temporary_database(path):
    """Store one result per unique read header."""
    conn = sqlite3.connect(str(path))
    # Safe for disposable scratch data; avoids journal overhead.
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    conn.execute("PRAGMA cache_size=-8192")  # Approx. 8 MiB SQLite cache
    conn.execute(f"""
        CREATE TABLE reads (
            header TEXT PRIMARY KEY,
            proportion REAL NOT NULL,
            size INTEGER NOT NULL,
            Yq12_hits INTEGER NOT NULL,
            Y_specific_hits INTEGER NOT NULL,
            Y_specific_proportion REAL NOT NULL,
            Y_specific_fraction REAL NOT NULL,
            Y_specific_distinct INTEGER NOT NULL,
            specificity_pass INTEGER NOT NULL,
            classification_attempted INTEGER NOT NULL,
            {", ".join(c + " INTEGER NOT NULL" for c in BP_COLS)}
        )
    """)
    return conn


def read_fastq_multithreaded(path, conn, num_threads=16, batch_size=128, records=None, fastq_backend="gzip"):
    """Bound outstanding reads, stream results to SQLite, accumulate marker counts."""
    input_reads = input_bp = possible_windows = 0
    total_markers = np.zeros(MARKER_N, dtype=np.int64)
    # Compile before launching workers (including segmentation).
    dummy = np.frombuffer(b"ACGT" * 16, dtype=np.uint8)
    _scan_windows(dummy, K_VALUE, K_MASK, _B2I_ARR, KNOWN_D, Y_SPECIFIC, MARKER_LOOKUP, np.zeros(MARKER_N, np.int64))
    if FAST_SCREENS is not None:
        scan_windows_screened(dummy, K_VALUE, K_MASK, _B2I_ARR, KNOWN_D, Y_SPECIFIC, MARKER_LOOKUP, np.zeros(MARKER_N, np.int64), *FAST_SCREENS)
    distinct_specific(np.full(64-K_VALUE+1, -1, dtype=np.int32), Y_SPECIFIC, CANONICAL_CODES)
    _scan_positions(dummy, K_VALUE, K_MASK, _B2I_ARR, KNOWN_D)
    segment_read(np.full(64-K_VALUE+1, -1, dtype=np.int32), 64, K_VALUE, *SEG_PARAMS, TRAIN_MASKS, LOGP)
    cols = ['header', 'proportion', 'size'] + SPEC_COLS + BP_COLS
    sql = (f"INSERT INTO reads ({','.join(cols)}) VALUES ({','.join('?' for _ in cols)}) "
           "ON CONFLICT(header) DO UPDATE SET " +
           ','.join(f'{c}=excluded.{c}' for c in cols[1:]))
    # Keep the last result for duplicate headers, but count markers in every record.
    pending = deque()
    outstanding_limit = max(2, num_threads * 2)
    uncommitted = 0

    def consume(future):
        nonlocal uncommitted, input_reads, input_bp, possible_windows
        results, counts = future.result()
        total_markers[:] += counts
        conn.executemany(sql, (
            (header, prop, size, *metrics, *lengths)
            for header, prop, size, lengths, metrics in results
        ))
        for _, _, size, _, _ in results:
            input_reads += 1
            input_bp += size
            possible_windows += max(size-K_VALUE+1, 0)
        uncommitted += len(results)
        if uncommitted >= 65536:
            conn.commit()
            uncommitted = 0

    with ThreadPoolExecutor(max_workers=num_threads) as ex, closing(stream_fastq(path, fastq_backend) if records is None else records) as stream:
        while True:
            reads = list(islice(stream, batch_size))
            if not reads:
                break
            pending.append(ex.submit(_process_read_batch, reads))
            if len(pending) >= outstanding_limit:
                consume(pending.popleft())
        while pending:
            consume(pending.popleft())
    conn.commit()
    return input_reads, input_bp, possible_windows, total_markers


def gate_dict(hits, proportion, fraction, distinct):
    return dict(min_hits=hits, min_proportion=proportion,
                min_fraction=fraction, min_distinct=distinct)


def calibration_gates():
    # Experimental gates; no threshold is asserted to be biologically validated.
    return {
        'no_gate': gate_dict(0, 0.0, 0.0, 0),
        'lenient': gate_dict(10, 0.001, 0.01, 2),
        'moderate': gate_dict(20, 0.01, 0.05, 5),
        'strict': gate_dict(50, 0.02, 0.10, 10),
        'very_strict': gate_dict(100, 0.05, 0.20, 20),
    }


def write_outputs(conn, output_path, summary_path, depth, args, cache_meta,
                  specificity_meta, input_reads, input_bp, rows_per_chunk=10000):
    """Aggregate raw and normalized lengths; never count rejected reads in primary estimates."""
    cols = ['header', 'proportion', 'size'] + SPEC_COLS + BP_COLS
    norm_cols = ['normalized' + f for f in FAMILIES]
    out_cols = ['proportion', 'size', 'Depth', 'normalizedSize'] + BP_COLS + norm_cols + SPEC_COLS
    cutoffs = sorted(set(args.cutoffs))
    profiles = {'configured': SPEC_GATE}
    if CALIBRATE:
        profiles.update(calibration_gates())
    counts = {name: [0]*len(cutoffs) for name in profiles}
    totals = {name: [[0]*7 for _ in cutoffs] for name in profiles}
    pre_counts = [0]*len(cutoffs)
    pre_bp = [0]*len(cutoffs)
    valid_depth = depth is not None and math.isfinite(depth) and depth > 0
    cur = conn.execute(f"SELECT {','.join(cols)} FROM reads ORDER BY rowid")
    first = True
    total_reads = attempted_reads = unique_bp = accepted_reads = 0
    while True:
        rows = cur.fetchmany(rows_per_chunk)
        if not rows:
            break
        df = pd.DataFrame.from_records(rows, columns=cols).set_index('header')
        df.index.name = None
        prop = df['proportion'].to_numpy()
        attempted = df['classification_attempted'].to_numpy(dtype=bool)
        accepted = df['specificity_pass'].to_numpy(dtype=bool)
        total_reads += len(df)
        attempted_reads += int(attempted.sum())
        accepted_reads += int(accepted.sum())
        raw = df[['size'] + BP_COLS].to_numpy(dtype=np.int64)
        unique_bp += int(raw[:,0].sum())
        if not np.array_equal(raw[:,0], raw[:,1:].sum(axis=1)):
            raise RuntimeError('Repeat classification length accounting failed')
        if np.any(accepted & ~attempted):
            raise RuntimeError('Accepted read was not classified')
        candidates = (prop > 0) & (prop >= cutoffs[0])
        profile_masks = {'configured': accepted}
        if CALIBRATE:
            for name, gate in profiles.items():
                if name == 'configured':
                    continue
                profile_masks[name] = (candidates & attempted &
                    (df['Y_specific_hits'].to_numpy() >= gate['min_hits']) &
                    (df['Y_specific_proportion'].to_numpy() >= gate['min_proportion']) &
                    (df['Y_specific_fraction'].to_numpy() >= gate['min_fraction']) &
                    (df['Y_specific_distinct'].to_numpy() >= gate['min_distinct']))
        for j, cutoff in enumerate(cutoffs):
            before = candidates & (prop >= cutoff)
            pre_counts[j] += int(before.sum())
            pre_bp[j] += int(raw[before,0].sum())
            for name, mask in profile_masks.items():
                keep = before & mask
                counts[name][j] += int(keep.sum())
                for f, value in enumerate(raw[keep].sum(axis=0)):
                    totals[name][j][f] += int(value)
        if not args.summary_only:
            df['classification_attempted'] = attempted
            df['specificity_pass'] = accepted
            if args.eligible_only_csv:
                df = df.loc[accepted].copy()
            df['Depth'] = depth
            df['normalizedSize'] = df['size']/depth if valid_depth else np.nan
            for c, nc in zip(BP_COLS, norm_cols):
                df[nc] = df[c]/depth if valid_depth else np.nan
            df[out_cols].to_csv(output_path, mode='w' if first else 'a', header=first)
        first = False
    if first and not args.summary_only:
        pd.DataFrame(columns=out_cols).to_csv(output_path)

    def normalize(v):
        return v / depth if valid_depth else None

    def estimates_for(name):
        estimates = {}
        for j, (cutoff, count, total) in enumerate(zip(cutoffs, counts[name], totals[name])):
            dyz1, dyz2 = normalize(total[1]), normalize(total[2])
            c1 = dyz1 / args.dyz1_unit_length if valid_depth else None
            c2 = dyz2 / args.dyz2_unit_length if valid_depth else None
            entry = {'read_count': count,
                     'read_count_before_specificity': pre_counts[j],
                     'read_count_rejected_specificity': pre_counts[j]-count,
                     'Yq12_raw_bp_before_specificity': pre_bp[j],
                     'Yq12_raw_bp': total[0], 'Yq12_length_bp': normalize(total[0])}
            entry.update({f+'_raw_bp': v for f,v in zip(FAMILIES,total[1:])})
            entry.update({f+'_length_bp': normalize(v) for f,v in zip(FAMILIES,total[1:])})
            entry.update(DYZ1_copy_number=c1, DYZ2_copy_number=c2,
                         DYZ1_DYZ2_ratio=c1/c2 if c2 else None)
            estimates[str(cutoff)] = entry
        return estimates

    estimates = estimates_for('configured')
    sample = args.sample or Path(args.input).name
    if args.sample is None:
        for suffix in ('.fastq.gz','.fq.gz','.fastq','.fq','.bam','.cram'):
            if sample.endswith(suffix):
                sample = sample[:-len(suffix)]
                break
    summary = {'sample':sample, 'LRKmer_version':'1.0', 'kmer_size':args.kmer_size,
               'AMN_depth': depth,
               'normalization_valid':valid_depth,
               'subunit_lengths_bp':{'DYZ1':args.dyz1_unit_length,'DYZ2':args.dyz2_unit_length},
               'segmentation': {'window_size':args.window_size,'step_size':args.step_size,
                                'min_support':args.min_support,'min_informative':args.min_informative,
                                'min_informative_fraction':args.min_informative_fraction,
                                'log_margin':args.log_margin,'smoothing':args.smoothing,
                                'voting':'frequency log-score; equal family priors; pooled background smoothing; training-only compatibility and local evidence; ties unresolved'},
               'classification_cache':cache_meta,
               'specificity_cache':specificity_meta,
               'specificity_gate':SPEC_GATE,
               'input_statistics':{'FASTQ_records':input_reads, 'FASTQ_bases':input_bp,
                                   'unique_read_header_bases':unique_bp,
                                   'duplicate_header_records':input_reads-total_reads},
               'read_selection': {'minimum_classification_proportion':cutoffs[0],
                                  'summary_cutoffs':cutoffs,
                                  'unique_read_headers':total_reads,
                                  'classification_attempted_read_headers':attempted_reads,
                                  'specificity_pass_read_headers':accepted_reads,
                                  'calibration_mode':CALIBRATE,
                                  'specificity_denominators':'proportion = specific hits / all possible k-mers; fraction = specific hits / original library hits; distinct = canonical specific markers among original library hits',
                                  'distinct_not_evaluated_value':-1,
                                  'classification_skipped_read_headers':total_reads-attempted_reads,
                                  'csv_scope':'not_written' if args.summary_only else ('eligible_only' if args.eligible_only_csv else 'all_reads'),
                                  'skipped_read_encoding':'zero family lengths; full read length in Unclassified; classification_attempted=false',
                                  'normalization_scope':'all eligible records, before classification gating'},
               'estimates':estimates}
    if CALIBRATE:
        summary['specificity_calibration'] = {
            name: {'gate': gate, 'estimates': estimates_for(name)}
            for name, gate in profiles.items() if name != 'configured'}
    # Write the JSON report after estimation and validation.
    if not valid_depth:
        warnings.warn('AMN depth is zero or invalid; normalized estimates are null in JSON and missing in CSV')
    return summary


def main():
    global SEG_PARAMS, MIN_CLASSIFY_PROPORTION, SPEC_GATE, CALIBRATE, MARKER_LOOKUP, MARKER_N, FAST_SCREENS
    args = parse_args()
    if args.kmer_size != 24: raise ValueError("The classifier and marker panels require k=24")
    models, panel_sha, amn_rows, marker_rows = estimation.load_panels()
    if args.weighted_model not in models: raise ValueError("Unknown weighted model")
    satellite_panel = None if args.no_satellite_correction else estimation.load_satellite_panel()
    if satellite_panel is not None:
        marker_rows = estimation.extend_rows(marker_rows, satellite_panel)
    MARKER_LOOKUP = estimation.oriented_lookup(marker_rows)
    MARKER_N = len(marker_rows)
    if not 1 <= args.kmer_size <= 31 or (args.threads is not None and args.threads < 1) or args.batch_size < 1:
        raise ValueError('Invalid k-mer size, thread count or batch size')
    if (args.window_size < args.kmer_size or not 1 <= args.step_size <= args.window_size or
        not math.isfinite(args.log_margin) or args.log_margin < 0 or
        not 0 < args.smoothing <= 1 or
        args.min_informative < 1 or not 0.5 <= args.min_support <= 1 or
        not 0 <= args.min_informative_fraction <= 1 or
        not all(math.isfinite(v) and v > 0 for v in (args.dyz1_unit_length,args.dyz2_unit_length)) or
        not all(math.isfinite(c) and 0 <= c <= 1 for c in args.cutoffs)):
        raise ValueError('Invalid segmentation, cutoff or repeat unit parameters')
    if (args.min_y_specific_hits < 0 or args.min_y_specific_distinct < 0 or
            not all(math.isfinite(v) and 0 <= v <= 1 for v in
                    (args.min_y_specific_proportion, args.min_y_specific_fraction))):
        raise ValueError('Invalid Y-specific gate thresholds')
    SPEC_GATE = gate_dict(args.min_y_specific_hits, args.min_y_specific_proportion,
                          args.min_y_specific_fraction, args.min_y_specific_distinct)
    CALIBRATE = args.calibrate_specificity
    MIN_CLASSIFY_PROPORTION = min(args.cutoffs)
    print(f'Specificity gate: {SPEC_GATE}; calibration mode: {CALIBRATE}', flush=True)
    print(f"Repeat classification minimum proportion: {MIN_CLASSIFY_PROPORTION:g}; marker scanning uses all reads", flush=True)
    SEG_PARAMS = (args.window_size,args.step_size,args.min_support,args.min_informative,args.min_informative_fraction,args.log_margin)
    k = args.kmer_size
    fastq_path = require_file(args.input,'Input reads')
    fmt=ai.detect_format(fastq_path,args.input_format)
    if fmt != 'fastq' and args.fastq_backend != 'auto':
        raise ValueError('--fastq-backend applies only to FASTQ input')
    backend = input_backends.resolve_backend(fastq_path, args.fastq_backend) if fmt == 'fastq' else 'samtools'
    reserve = 2 if backend == 'isal_threaded' else 1
    budget = available_cpus()
    if args.threads is None:
        args.threads = min(8, max(1, budget - reserve))
    if args.threads + reserve > budget:
        warnings.warn(f'{args.threads} workers plus input/main CPU allowance exceed detected {budget}-CPU budget')
    print(f'Input backend: {backend}; classification workers: {args.threads}; detected CPU budget: {budget}', flush=True)
    if fmt=='fastq' and args.reference: raise ValueError('--reference is only for alignment-file decoding')
    reference=require_file(args.reference,'Decoding reference') if args.reference else None
    alignment_stats=Counter({k:0 for k in ('alignment_records','secondary_or_supplementary_skipped','primary_records','mapped_primary','unmapped_primary','duplicate_flagged_primary','qcfail_flagged_primary')})
    cache_dir = Path(args.cache_dir).expanduser().resolve()
    requested_path = Path(args.output).expanduser().resolve()
    summary_path = Path(args.summary_json or requested_path.with_suffix('.json')).expanduser().resolve()
    output_path = requested_path if requested_path.suffix.lower() not in ('', '.json') else requested_path.with_suffix('.csv')
    if summary_path.exists(): raise FileExistsError(summary_path)
    if output_path == summary_path:
        raise ValueError('CSV and JSON paths must differ')
    known_path = require_file(cache_dir/f'known_k{k}.npy','Known k-mer cache')
    class_path = require_file(args.class_cache or cache_dir/f'known_class_k{k}.npy','Classification cache')
    meta_path = require_file(args.class_meta or class_path.with_suffix('.json'),'Classification metadata')
    freq_path = require_file(args.frequency_cache or cache_dir/f'known_frequency_k{k}.npy','Frequency cache')
    freq_meta_path = require_file(args.frequency_meta or freq_path.with_suffix('.json'),'Frequency metadata')
    specific_path = require_file(args.y_specific_mask or cache_dir/'Y_specific_mask_k24.npy', 'Y-specific retention mask')
    specific_meta_path = require_file(args.y_specific_meta or specific_path.parent/'Y_specific_k24.json', 'Specificity metadata')
    protected = {fastq_path, known_path, class_path, meta_path, freq_path, freq_meta_path, specific_path, specific_meta_path}
    if reference: protected.add(reference)
    if summary_path in protected or (not args.summary_only and output_path in protected):
        raise ValueError('Output path would overwrite an input or cache')
    if not args.summary_only and output_path.exists(): raise FileExistsError(output_path)
    summary_path.parent.mkdir(parents=True,exist_ok=True)
    output_path.parent.mkdir(parents=True,exist_ok=True)
    from verify_classifier import verify
    verify({'known_k24.npy':known_path,'known_class_k24.npy':class_path,'known_frequency_k24.npy':freq_path,'Y_specific_mask_k24.npy':specific_path,'Y_specific_k24.json':specific_meta_path})
    print('Loading k-mer and repeat classification caches...',flush=True)
    load_kmer_cache(k,str(cache_dir),class_path,meta_path,freq_path,freq_meta_path,args.smoothing,
                    specific_path,specific_meta_path)
    FAST_SCREENS = build_screens(KNOWN_D, MARKER_LOOKUP) if args.fast_screen else None
    print("Scan mode: " + ("lossless bitset screen" if args.fast_screen else "original exact lookup"), flush=True)
    sm = load_json(specific_meta_path)
    specificity_meta = {'mask_path': str(specific_path), 'mask_sha256': sha256_file(specific_path),
                        'metadata_sha256': sha256_file(specific_meta_path),
                        'panel': sm.get('panel'), 'reference': sm.get('reference'),
                        'chromosomes': sm.get('chromosomes'),
                        'retained_encoded_entries': int(Y_SPECIFIC.sum()),
                        'specificity_limit': 'No observed exact match in screened reference only'}
    cache_meta = load_json(meta_path)
    cache_info = {'known_sha256':cache_meta['known_sha256'], 'class_sha256':sha256_file(class_path)}
    fm = load_json(freq_meta_path)
    cache_info.update(frequency_sha256=fm['frequency_sha256'], frequency_file=freq_path.name,
                      frequency_matched_windows=fm['matched_windows'])
    temp_parent = None
    if args.temp_dir:
        temp_parent = Path(args.temp_dir).expanduser().resolve()
        temp_parent.mkdir(parents=True,exist_ok=True)
    print('Scanning reads...',flush=True)
    with tempfile.TemporaryDirectory(prefix='lrkmer_',dir=temp_parent) as scratch:
        conn = _make_temporary_database(Path(scratch)/'reads.sqlite3')
        try:
            input_reads, input_bp, possible_windows, marker_counts = read_fastq_multithreaded(str(fastq_path),conn,args.threads,args.batch_size, records=None if fmt=='fastq' else ai.stream_alignment(fastq_path,fmt,alignment_stats,reference,args.samtools), fastq_backend=backend)
            info = dict(records=input_reads,bases=input_bp,possible_24mer_windows=possible_windows,eta_length=possible_windows/input_bp if input_bp else 0.0)
            dep = estimation.depth_estimate(marker_counts,info,amn_rows)
            summary = write_outputs(conn,output_path,summary_path,dep['apparent_mean'],args,cache_info,specificity_meta,input_reads,input_bp)
            summary['input_format']=fmt
            summary['scan_mode'] = "lossless_bitset" if args.fast_screen else "original"
            summary['input_backend'] = backend
            summary['classification_workers'] = args.threads
            if fmt!='fastq': summary['alignment_input']={'records':dict(alignment_stats),'decoding_reference':str(reference) if reference else None}
            result = estimation.make_result(summary,marker_counts,info,models,panel_sha,amn_rows,marker_rows,dep,satellite_panel,args.weighted_model,args.details)
            estimation.amn.write_json(summary_path,result)
            print(f"Saved {summary_path}; hybrid: {result['estimates']['hybrid']['status']}; SC-ratio: {result['estimates']['SC-ratio']['status']}; SC-absolute: {result['estimates']['SC-absolute']['status']}",flush=True)
        finally:
            conn.close()


if __name__ == '__main__':
    main()
