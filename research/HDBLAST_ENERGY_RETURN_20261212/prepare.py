"""Verify the archived input before unpacking it."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
ARCHIVE=ROOT/'previous/HDBLAST_FIRST_SCREENING_20261212.zip'
BASE=ROOT/'base'
HASH='226c7a7cd6ee54891ab45d6a6de128623d26d43dd4468024625be8f6cfe7e001'

if __name__=='__main__':
    if sha256(ARCHIVE.read_bytes()).hexdigest()!=HASH:
        raise ValueError('Unexpected prior ZIP')
    with ZipFile(ARCHIVE) as prior:
        if not BASE.exists():
            prior.extractall(BASE)
        for name in prior.namelist():
            if (BASE/name).read_bytes()!=prior.read(name):
                raise ValueError(name)
    print('Verified Cloud 8 archive and extracted its inputs.')
