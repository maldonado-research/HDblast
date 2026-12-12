"""Verify the archived input before unpacking it and preparing the prior study."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'previous/HDBLAST_WAVE_CURRENT_20261212.zip'
BASE=ROOT/'base'
HASH='fea434f8df6fc1252a2f402bb9450850cf53db87e2c424aa7cf6f6196cb9fe1e'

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
    print('Verified Cloud 5 archive and prepared its receiver.')
