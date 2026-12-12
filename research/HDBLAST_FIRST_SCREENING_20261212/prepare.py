"""Verify the archived input before unpacking it and preparing the prior study."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'previous/HDBLAST_SHELL_CURRENT_20261212.zip'
BASE=ROOT/'base'
HASH='e25111163762a0630530df4dee19e2c44001f28076ad1b3c501049dd94236e77'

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
    print('Verified Cloud 7 archive and prepared its inputs.')
