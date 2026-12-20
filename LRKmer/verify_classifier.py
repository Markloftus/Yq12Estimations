"""Check the five locked classifier files; metadata checks occur during cache loading."""
import json, hashlib
from pathlib import Path
HERE=Path(__file__).resolve().parent

def verify(files):
    for name,digest in json.loads((HERE/'classifier_lock.json').read_text()).items():
        h=hashlib.sha256()
        with Path(files[name]).open('rb') as f:
            for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
        if h.hexdigest()!=digest:raise ValueError(f'Classifier checksum mismatch: {files[name]}')
