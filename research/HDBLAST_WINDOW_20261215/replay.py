"""Reproduce this edition from its directory. Python 3.12, standard library."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    root = Path(__file__).resolve().parent
    for row in (root/'SHA256SUMS').read_text().splitlines():
        digest, path = row.split('  ', 1)
        assert sha256((root/path).read_bytes()).hexdigest() == digest, path
    for script in ('certify', 'words', 'ladder', 'fock', 'diagrams', 'sixth', 'radius',
                   'redistribution', 'scatter', 'variance', 'strength'):
        print('Checking', script, flush=True)
        subprocess.run([sys.executable, '-I', '-B', script+'.py'], cwd=root, check=True)
    html = (root.parent.parent/'site/window/index.html').read_text()
    for target in ('brief.pdf', 'window.md', 'diagrams.md', 'radius.md',
                   'ladder.md', 'scattering.md', 'variance.md', 'strength.md',
                   'expansion.md', 'dispersion.md', 'README.md'):
        assert (root/target).is_file()
        assert '/'+root.name+'/'+target+'"' in html
    assert 'zenodo.org/records/25247511' in html
    print('Window checks passed')


if __name__ == '__main__':
    main()
