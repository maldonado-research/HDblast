"""Check local materials, then run each numerical check in isolation."""
import os
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    root = Path(__file__).resolve().parent
    manifest = (root/'SHA256SUMS').read_text().splitlines()
    for line in manifest:
        digest, name = line.split('  ', 1)
        assert sha256((root/name).read_bytes()).hexdigest() == digest, name
    site = root.parents[1]/'site/transfer/index.html'
    html = site.read_text()
    for name in ('brief.pdf', 'resonant.md', 'shell.md', 'README.md', 'dephasing.md', 'kinetic.md'):
        assert (root/name).is_file()
        assert '/'+root.name+'/'+name+'"' in html
    assert 'zenodo.org/records/25249393' in html
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for script in ('resonant', 'shell', 'grid', 'grid_exact', 'detuning_check',
                   'record_check', 'pulse', 'spectrum', 'dephasing', 'slow',
                   'noisy_shell', 'kinetic'):
        print('Checking', script, flush=True)
        options = ['--cross-check'] if script == 'grid_exact' else []
        subprocess.run([sys.executable, '-I', '-B', script+'.py', *options],
                       cwd=root, env=env, check=True)
    print('Transfer checks passed')


if __name__ == '__main__':
    main()
