"""Verify the archived input before unpacking it and preparing the prior study."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'previous/HDBLAST_QUANTUM_PULSE_20261212.zip'
BASE=ROOT/'base'
HASH='d0d21bbed2feb9808678c2de6658fd5eb6e1ff039b97c2c2660a821fc6e8b4a2'

if __name__=='__main__':
    if sha256(ARCHIVE.read_bytes()).hexdigest()!=HASH:
        raise ValueError('Unexpected prior ZIP')
    with ZipFile(ARCHIVE) as prior:
        if not BASE.exists():
            prior.extractall(BASE)
        for name in prior.namelist():
            if (BASE/name).read_bytes()!=prior.read(name):
                raise ValueError(name)
    subprocess.run([sys.executable,'-I','-B','prepare.py'],cwd=BASE,check=True)
    print('Verified Cloud 6 archive and prepared its inputs.')
