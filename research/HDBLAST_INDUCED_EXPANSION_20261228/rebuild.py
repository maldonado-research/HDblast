"""Recompute every saved reverse derivative in fresh temporary directories."""
from pathlib import Path
import sys, subprocess, tempfile
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from tables import plans,compare

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    with tempfile.TemporaryDirectory() as folder:
        for key,items in plans.items():
            for src in 'BA':
                subprocess.run([sys.executable,'-IB',str(root/'calculate.py'),src,
                                *map(str,key),*items],cwd=folder,check=True)
        compare(Path(folder)/'scratch')
