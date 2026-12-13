"""Verify the archived input before unpacking it."""
import subprocess,sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'previous/HDBLAST_ENERGY_RETURN_20261212.zip'
BASE=ROOT/'base'
HASH='dbd99451349777d64fdaa5fc1a91a96f648f46c80e13347001e0c593255a00a0'

if __name__=='__main__':
    if sha256(ARCHIVE.read_bytes()).hexdigest()!=HASH:
        raise ValueError('Unexpected prior ZIP')
    with ZipFile(ARCHIVE) as prior:
        if not BASE.exists():
            prior.extractall(BASE)
        for name in prior.namelist():
            if (BASE/name).read_bytes()!=prior.read(name):
                raise ValueError(name)
    subprocess.run([sys.executable,"-I","-B","prepare.py"],cwd=BASE,check=True)
    print('Verified Cloud 9 archive and extracted its inputs.')
