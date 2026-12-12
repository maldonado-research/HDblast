"""Unpack verified #237 inputs locally. Recreate the two traces absent from Git."""
from hashlib import sha256
import os
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
PREVIOUS = ROOT/'previous/HDBLAST_GAUGE_HEATING_20261212.zip'
BASE = ROOT/'base'
DIGEST = '557731b0bfa8846d8dbe87207081239f09a9506fe4662b1e6575fc9f4309b0a5'


def prepare():
    if sha256(PREVIOUS.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Prior study archive has changed')
    with ZipFile(PREVIOUS) as z:
        if not BASE.exists():
            z.extractall(BASE)
        for item in z.infolist():
            if not item.is_dir() and (BASE/item.filename).read_bytes()!=z.read(item):
                raise ValueError('Unexpected input '+item.filename)
    for mix in (0,1):
        name=f'drive_{mix}.npz'
        paths=[ROOT/d/name for d in ('study','raw')]
        if not any(p.exists() for p in paths):
            with TemporaryDirectory() as tmp:
                subprocess.run([sys.executable,'-I','-B',str(ROOT/'study/waves.py'),
                                'primary',str(mix),'16384',tmp],check=True,
                               env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
                copyfile(Path(tmp)/name,paths[0])
        source=next(p for p in paths if p.exists())
        for p in paths:
            if not p.exists(): copyfile(source,p)
    print('Verified previous edition and prepared both pulse traces')


if __name__=='__main__':
    prepare()
