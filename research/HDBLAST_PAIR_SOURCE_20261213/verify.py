"""Run in place or on the unzipped study. Optionally pass the parent ZIP."""
from pathlib import Path
from zipfile import ZipFile
import hashlib
import io
import os
import subprocess
import sys


root = Path(__file__).resolve().parent
old = root/'previous'


def checked(data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError('SHA-256 mismatch for '+digest)
    return data


def prepare():
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        checked((root/name).read_bytes(), digest)

    if len(sys.argv) > 1:
        parent = checked(Path(sys.argv[1]).read_bytes(),
                         'b6bdf87e0509e5f620695243a5c3b2a25377414798f476772f07205f223535bf')
        with ZipFile(io.BytesIO(parent)) as z:
            for key, target in [('paths.npz',root/'paths.npz'),('excursion.py',old/'excursion.py'),
                                ('previous/inputs.zip',old/'inputs.zip'),
                                ('previous/SHA256SUMS',old/'SHA256SUMS')]:
                if z.read(key) != target.read_bytes():
                    raise ValueError(key)
        print('Verified inputs and shell checker against parent ZIP.', flush=True)

    with ZipFile(old/'inputs.zip') as z:
        for line in (old/'SHA256SUMS').read_text().splitlines():
            digest, name = line.split('  ', 1)
            if name not in ('base/input.json','base/runs.json','lower0.json','lower1.json'):
                raise ValueError(name)
            data = checked(z.read(name), digest)
            dest = old/'base'/name
            dest.parent.mkdir(exist_ok=True, parents=True)
            if not dest.exists():
                dest.write_bytes(data)
            checked(dest.read_bytes(), digest)


if __name__ == '__main__':
    prepare()
    for name in ('previous/excursion', 'scattering', 'levels', 'cone', 'rectangular', 'windows',
                 'proper', 'counterpulse', 'opposite', 'opposite_check'):
        subprocess.run([sys.executable, '-I', '-B', name+'.py'], cwd=root, check=True,
                       env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
        print('Verified', name, flush=True)
