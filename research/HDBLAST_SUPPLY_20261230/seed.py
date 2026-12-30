"""Repeat the pilot with a small timelike seed from the initial surface."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from collect_wave import cases,system,calc,save
from discharge import release
if __name__=='__main__':
    folder=Path(sys.argv[1])/'seed'
    folder.mkdir(exist_ok=True,parents=True)
    wave=system('pilot')
    values=[]
    for case in cases:
        d=calc('pilot',case,folder,wave,seedv=.001)
        r,path=release(folder,'pilot',case)
        values.append(dict(d,**r))
        save(folder/'seed.csv',values)
