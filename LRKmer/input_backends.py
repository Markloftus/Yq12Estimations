"""FASTQ readers. Standard four-line ASCII FASTQ, LF or CRLF."""
import gzip
import io
from contextlib import contextmanager

@contextmanager
def binary_handle(path, backend='gzip', dec_threads=1, buffer_size=0):
    compressed = str(path).lower().endswith('.gz')
    if not compressed:
        raw = open(path, 'rb')
    elif backend == 'gzip':
        raw = gzip.open(path, 'rb')
    elif backend == 'isal':
        from isal import igzip
        raw = igzip.open(path, 'rb')
    elif backend == 'isal_threaded':
        from isal import igzip_threaded
        raw = igzip_threaded.open(path, 'rb', threads=dec_threads)
    else:
        raise ValueError(f'Unknown backend {backend}')
    with raw:
        if buffer_size:
            with io.BufferedReader(raw, buffer_size=buffer_size) as buf:
                yield buf
        else:
            yield raw


def stream_fastq(path, backend='gzip', parser='text', dec_threads=1, buffer_size=0):
    if parser == 'text' and backend == 'gzip' and not buffer_size:
        opener = gzip.open if str(path).lower().endswith('.gz') else open
        with opener(path, 'rt') as fh:
            yield from text_records(fh)
        return
    with binary_handle(path, backend, dec_threads, buffer_size) as fh:
        if parser == 'text':
            with io.TextIOWrapper(fh) as text:
                yield from text_records(text)
        elif parser == 'binary':
            yield from binary_records(fh)
        else:
            raise ValueError(f'Unknown parser {parser}')


def text_records(fh):
    while True:
        h = fh.readline()
        if not h: return
        s = fh.readline(); plus = fh.readline(); qual = fh.readline().rstrip('\r\n')
        if not h.startswith('@') or not plus.startswith('+') or not s.strip() or len(s.rstrip('\r\n')) != len(qual):
            raise ValueError('Malformed four-line FASTQ record: ' + h.strip())
        yield h.strip(), s.strip()


def binary_records(fh):
    readline = fh.readline
    while True:
        h = readline()
        if not h: return
        s = readline(); plus = readline(); qual = readline().rstrip(b'\r\n')
        seq = s.strip()
        if (not h.startswith(b'@') or not plus.startswith(b'+') or not seq or
                len(s.rstrip(b'\r\n')) != len(qual)):
            raise ValueError('Malformed four-line FASTQ record: ' + repr(h[:160]))
        # Match text stripping for the four extra ASCII control whitespace characters.
        # Reject non-ASCII sequence/quality and CR-only or embedded CR records.
        if not s.isascii() or not qual.isascii() or b'\r' in s.rstrip(b'\r\n') or b'\r' in qual or b'\r' in h.rstrip(b'\r\n') or b'\r' in plus.rstrip(b'\r\n'):
            raise ValueError('Binary FASTQ requires ASCII sequence/quality and LF or CRLF')
        if seq[0] in (28,29,30,31) or seq[-1] in (28,29,30,31):
            seq = s.decode('ascii').strip().encode('ascii')
            if not seq: raise ValueError('Empty FASTQ sequence')
        # Preserve original header strings and duplicate accounting.
        yield h.decode('utf-8').strip(), seq



def resolve_backend(path, requested):
    if not str(path).lower().endswith('.gz'):
        return 'plain'
    if requested == 'gzip':
        return 'gzip'
    try:
        if requested == 'isal':
            from isal import igzip
        else:
            from isal import igzip_threaded
    except ImportError:
        if requested == 'auto':
            return 'gzip'
        raise RuntimeError('Requested ISA-L backend is unavailable; install isal or use --fastq-backend gzip')
    return 'isal_threaded' if requested == 'auto' else requested
