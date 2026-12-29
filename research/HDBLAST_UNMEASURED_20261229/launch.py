"""Recreate the four quantum launch grids with the same ground-state switch."""
import sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'HDBLAST_PROBE_20261229'))
from emit import one
from switch import ramp


def produce(folder,grids):
    folder.mkdir(parents=True,exist_ok=True)
    for tag in grids:
        assert tag in ('three','adapt','large','full')
        for b in (0,1):
            label=f'B10b{b}_{tag}'
            wave,u,_=one('B',10,b,tag)
            for stage in (['p','z'] if b else ['p']):
                state,_=ramp(wave,u if stage=='p' else wave.u,.15,75)
                assert abs(np.vdot(state,state)-1)<1.e-9
                np.save(folder/(label+stage+'final.npy'),state)
                print('Prepared',label,stage,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    produce(Path(sys.argv[1]),sys.argv[2:] or ['three','adapt','large','full'])
