#!/usr/bin/env python3
import argparse
import gzip
import importlib.util
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
PRINTABLE = bytes(range(33, 127))


def open_fastq(path):
    # Detect gzip by magic bytes, including gzip-compressed FASTQ without a .gz suffix.
    with path.open('rb') as f:
        compressed = f.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rb') if compressed else path.open('rb')


def fastq_records(path):
    """Read standard four-line Phred+33 FASTQ; reject truncated or malformed reads."""
    with open_fastq(path) as f:
        for n, header in enumerate(f, 1):
            seq, plus, qual = f.readline(), f.readline(), f.readline()
            if not seq or not plus or not qual:
                raise ValueError(f'{path}: truncated FASTQ record {n}')
            header, seq, plus, qual = (x.rstrip(b'\r\n') for x in (header, seq, plus, qual))
            if not header.startswith(b'@') or not header[1:].split() or not plus.startswith(b'+'):
                raise ValueError(f'{path}: invalid FASTQ header/separator at record {n}')
            if not seq or len(seq) != len(qual) or qual.translate(None, PRINTABLE):
                raise ValueError(f'{path}: invalid sequence/Phred+33 quality at record {n}')
            # SAM-like in-memory adapter must not allow whitespace/control characters.
            if seq.translate(None, PRINTABLE):
                raise ValueError(f'{path}: invalid sequence characters at record {n}')
            name = header[1:].split()[0]
            if plus[1:].split() and plus[1:].split()[0] != name:
                raise ValueError(f'{path}: FASTQ separator ID mismatch at record {n}')
            yield name, seq, qual


def pair_id(name):
    return name[:-2] if name.endswith((b'/1', b'/2')) else name


def fastq_as_records(paths):
    """Convert FASTQ records to in-memory SAM records.
    Every input read is one eligible unmapped record (flag 4), not a merged fragment.
    Pairing is validated but is not used for classification or marker counts.
    """
    streams = [fastq_records(p) for p in paths]
    try:
        if len(streams) == 1:
            for _, s, q in streams[0]:
                yield b'r\t4\t*\t0\t0\t*\t*\t0\t0\t' + s + b'\t' + q + b'\n'
        else:
            for n, (a, b) in enumerate(itertools.zip_longest(*streams), 1):
                if a is None or b is None:
                    raise ValueError(f'Paired FASTQ files contain different numbers of reads (pair {n})')
                if pair_id(a[0]) != pair_id(b[0]):
                    raise ValueError(f'Paired FASTQ IDs differ at pair {n}: {a[0]!r} versus {b[0]!r}')
                for _, s, q in (a, b):
                    yield b'r\t4\t*\t0\t0\t*\t*\t0\t0\t' + s + b'\t' + q + b'\n'
    finally:
        for stream in streams:
            stream.close()


def summary(full, sample):
    rec = full['recommended_estimate'] or {}
    lengths = rec.get('class_length_bp') or {}
    amn = full['AMN']; weighted = full['weighted']; info = full['input_statistics']
    status = full['status']
    result = dict(SRKmer_version=full['version'], sample=sample,
        input_format=full['input_format'], recommended_method=full['recommended_estimator'],
        weighted_model=full['weighted_model'], sequencing_depth_x=amn['apparent_mean'],
        subunit_lengths_bp=full['repeat_unit_lengths_bp'],
        estimates={'hybrid' if full['recommended_estimator']=='hybrid_optimized' else full['recommended_estimator']: dict(
            status=status, Yq12_length_bp=rec.get('Yq12_length_bp'),
            family_length_bp={k:lengths.get(k) for k in ('DYZ1','DYZ2','DYZ18','Yqhet_2k7bp','Yqhet_3k1bp','Unclassified')},
            DYZ1_copy_number=rec.get('DYZ1_copy_number'), DYZ2_copy_number=rec.get('DYZ2_copy_number'),
            DYZ1_DYZ2_copy_number_ratio=rec.get('DYZ1_DYZ2_ratio'),
            DYZ1_DYZ2_length_ratio=rec.get('DYZ1_length_ratio'))},
        qc=dict(flags=full['qc_flags'], reads_processed=info['records'], bases_processed=info['bases'],
            Yq12_reads_retained=sum(full['primary_only']['class_records'].values()),
            AMN_raw_mean=amn['raw_mean'], AMN_zero_marker_fraction=amn['qc']['zero_fraction'],
            weighted_DYZ1_zero_weight_fraction=weighted['DYZ1']['zero_weight_fraction'],
            weighted_DYZ2_zero_weight_fraction=weighted['DYZ2']['zero_weight_fraction'],
            missing_sequence_or_quality=full['missing_sequence_or_quality']),
        panel_sha256=dict(AMN=full['AMN_panel_sha256'], weighted=full['marker_panel_sha256'], ratio=full['ratio_model_sha256'],
            parent=full['parent_sha256'], known=full['known_sha256'], frequency=full['frequency_sha256'], Y_specific_mask=full['specific_mask_sha256']))
    # Unclassified bases are QC only, not a component of SRKmer's total.
    return result


def run_engine(args, output, stream, threads, records=None):
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
                      NUMEXPR_NUM_THREADS='1', NUMBA_NUM_THREADS=str(threads))
    spec = importlib.util.spec_from_file_location('srkmer_engine', HERE/'SRKmer-v1.0.py')
    core = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(core)
    core_args = [str(HERE/'SRKmer-v1.0.py'), '--threads', str(threads), '--out', str(output),
                 '--parent', str(args.parent), '--cache-dir', str(args.cache_dir),
                 '--require-locked-classifier', '--estimator', args.estimator,
                 '--benchmark-holdout', args.benchmark_holdout]
    original_argv, original_stdin = sys.argv, sys.stdin
    try:
        sys.argv = core_args
        sys.stdin = SimpleNamespace(buffer=stream)
        core.main(records=records)
    finally:
        sys.argv, sys.stdin = original_argv, original_stdin


def direct_records(alignment):
    # Read stored sequence and quality in the same orientation as SAM SEQ/QUAL.
    for record in alignment.fetch(until_eof=True):
        sequence = record.query_sequence
        quality = record.qual if sequence is not None else None
        yield record.flag, (sequence.encode('ascii') if sequence is not None else None), (quality.encode('ascii') if quality is not None else None)


def output_paths(output):
    """Resolve both output filenames from the requested prefix."""
    name = output.name
    if name.lower().endswith('.json'):
        name = name[:-5]
    for suffix in ('_finalsize', '_fullInfo'):
        if name.endswith(suffix):
            name = name[:-len(suffix)]
            break
    if not name or name in ('.', '..'):
        raise ValueError('Output prefix must have a nonempty filename')
    prefix = output.with_name(name)
    return prefix, prefix.with_name(name+'_finalsize.json'), prefix.with_name(name+'_fullInfo.json')


def publish_pair(stage, simple_path, full_path, report, full):
    """Serialize both before publishing; never overwrite; undo our first link on failure."""
    simple_stage, full_stage = stage/'simple.json', stage/'full.json'
    for path, payload in ((simple_stage, report), (full_stage, full)):
        with path.open('x') as f:
            json.dump(payload, f, indent=2, allow_nan=False)
            f.write('\n')
    os.link(full_stage, full_path)
    try:
        os.link(simple_stage, simple_path)
    except BaseException:
        if full_path.exists() and os.path.samefile(full_path, full_stage):
            full_path.unlink()
        raise


def main():
    p = argparse.ArgumentParser(description='SRKmer v1.0: alignment-independent short-read Yq12 estimation.')
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--input', type=Path, help='Single FASTQ, BAM or CRAM')
    g.add_argument('--fastq', nargs='+', type=Path, metavar='READS', help='One FASTQ or paired R1 and R2 (plain/gzip)')
    g.add_argument('--alignment', '--bam', '--cram', dest='alignment', type=Path, help='Whole-genome BAM or CRAM')
    p.add_argument('--out', '--out-prefix', required=True, type=Path, help='Output prefix (optional .json suffix); creates PREFIX_finalsize.json and PREFIX_fullInfo.json')
    p.add_argument('--threads', type=int, default=int(os.getenv('SLURM_CPUS_PER_TASK','8')))
    p.add_argument('--sample', help='Sample name; defaults to output filename stem')
    p.add_argument('--details', action='store_true', help='Full details are always written to PREFIX_fullInfo.json')
    p.add_argument('--reference', type=Path, default=os.getenv('SRKMER_REFERENCE'), help='Reference for CRAM decoding only, if required')
    p.add_argument('--input-backend', choices=['pysam','samtools'], default='pysam', help='BAM/CRAM reader (default: pysam; samtools is the alternative)')
    p.add_argument('--samtools', default=os.getenv('SAMTOOLS','samtools'), help='samtools executable for alignment quickcheck and optional SAM reader')
    p.add_argument('--parent', type=Path, default=os.getenv('SRKMER_PARENT',str(HERE/'yq12_CombinedUnion_1.0.txt')))
    p.add_argument('--cache-dir', type=Path, default=os.getenv('SRKMER_CACHE',str(HERE/'cache')))
    p.add_argument('--estimator', choices=['hybrid_optimized','hybrid_uncalibrated','classification_AMN','weighted'], default='hybrid_optimized', help='Select the estimation model; default: hybrid_optimized')
    p.add_argument('--benchmark-holdout', default='full', help='Research only: specify held-out model group')
    p.add_argument('--version', action='version', version='SRKmer 1.0')
    a = p.parse_args()
    if a.input:
        if a.input.suffix.lower() in ('.bam','.cram'): a.alignment=a.input
        else: a.fastq=[a.input]
    paths = a.fastq if a.fastq else [a.alignment]
    if a.fastq and not 1 <= len(paths) <= 2: p.error('--fastq accepts one or two paired files')
    if len({x.resolve() for x in paths}) != len(paths): p.error('Input files must be distinct')
    if any(not x.is_file() or x.stat().st_size == 0 for x in paths): p.error('Input file missing or empty')
    if a.threads < (1 if a.fastq else 2): p.error('FASTQ requires >=1 CPU; BAM/CRAM requires >=2 CPUs')
    if a.alignment and a.alignment.suffix.lower() not in ('.bam','.cram'): p.error('--alignment requires BAM or CRAM')
    if a.alignment and a.alignment.suffix.lower()=='.cram' and a.reference and (not a.reference.is_file() or not Path(str(a.reference)+'.fai').is_file()): p.error('Supplied reference requires FASTA and .fai')
    prefix, simple_path, full_path = output_paths(a.out)
    for path in (simple_path, full_path):
        if path.exists() or path.is_symlink(): p.error(f'Output already exists: {path}')
    if not a.parent.is_file(): p.error(f'Missing required classifier parent: {a.parent}')
    required=('known_k24.npy','known_frequency_k24.npy','known_frequency_k24.json','Y_specific_mask_k24.npy','Y_specific_k24.json')
    missing=[str(a.cache_dir/x) for x in required if not (a.cache_dir/x).is_file()]
    if missing: p.error('Missing required classifier cache files: '+', '.join(missing))
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.srkmer_', dir=prefix.parent, ignore_cleanup_errors=True) as tmp:
        raw=Path(tmp)/'raw.json'
        if a.fastq:
            stream=fastq_as_records(a.fastq)
            try: run_engine(a,raw,stream,a.threads)
            finally: stream.close()
        else:
            # Do not require mapping, sorting, index, or a reference except for CRAM decoding.
            subprocess.run([a.samtools,'quickcheck','-u','-v',str(a.alignment)],check=True)
            backend=a.input_backend
            default_workers=max(1,min(a.threads-1,a.threads*(3 if backend=='pysam' else 2)//(4 if backend=='pysam' else 3)))
            workers=int(os.getenv('SRK_CLASS_WORKERS',str(default_workers)))
            decoder=int(os.getenv('SRK_DECODER_THREADS',str(max(0,a.threads-workers-1))))
            if workers<1 or decoder<0 or workers+decoder+1>a.threads:
                raise ValueError('Workers + extra decoder threads + main decoder must fit --threads')
            if os.getenv('SRK_PROFILE')=='1':
                print('SRK_INPUT '+json.dumps(dict(backend=backend,workers=workers,decoder_extra_threads=decoder)),file=sys.stderr,flush=True)
            if backend=='pysam':
                try:
                    import pysam
                except ImportError as exc:
                    raise RuntimeError('Install pysam or use --input-backend samtools') from exc
                cram=a.alignment.suffix.lower()=='.cram'
                kwargs=dict(threads=decoder+1, check_sq=False, require_index=False)
                if cram and a.reference:
                    kwargs['reference_filename']=str(a.reference)
                with pysam.AlignmentFile(str(a.alignment),'rc' if cram else 'rb',**kwargs) as alignment:
                    run_engine(a,raw,None,workers,records=direct_records(alignment))
            elif backend=='samtools':
                cmd=[a.samtools,'view','-@',str(decoder)]
                if a.alignment.suffix.lower()=='.cram' and a.reference: cmd+=['-T',str(a.reference)]
                cmd+=[str(a.alignment)]
                with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc:
                    try: run_engine(a,raw,proc.stdout,workers)
                    except BaseException:
                        proc.kill(); proc.wait(); raise
                    if proc.wait(): raise RuntimeError('samtools decoding failed; no output published')
            else:
                raise ValueError('Invalid SRK_INPUT_BACKEND; use samtools or pysam')
        full=json.loads(raw.read_text())
        full.update(input_format='FASTQ' if a.fastq else a.alignment.suffix[1:].upper(), input_files=[x.name for x in paths], paired_fastq=bool(a.fastq and len(paths)==2))
        sample=a.sample or prefix.name
        full['sample']=sample
        report=summary(full,sample)
        publish_pair(Path(tmp), simple_path, full_path, report, full)
    print(f'Saved {simple_path}')
    print(f'Saved {full_path}')

if __name__ == '__main__': main()
