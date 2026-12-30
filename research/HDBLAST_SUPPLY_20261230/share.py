"""Send half the harvested energy to an identical uncoupled receiver."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from discharge import release,LostSpeed,save,grids,cases,stroke

def compare(folder,tag,factor):
    out=[]
    dt=.12/(grids[tag][-1]*factor)
    for case in cases:
        try:
            r,path=release(folder,tag,case,factor=factor,fraction=.5)
            z=['complete',r['T'],1.,r['left'],r['balance']]
        except LostSpeed as e:
            row,s,p=e.args
            z=['boundary',row['t'],row['s']/stroke,row['D'],row['defect']]
        except TimeoutError as e:
            z=['outside',e.args[0],1.,'','']
        print(tag,case,factor,z,flush=True)
        out.append(dict(run=tag+'_'+case,factor=factor,step=dt,
                        **dict(zip(['status','time','progress','remaining','defect'],z))))
    return out

if __name__=='__main__':
    folder=Path(sys.argv[1])
    for tag in sys.argv[2:]:
        save(folder/(tag+'_share.csv'),compare(folder,tag,1)+compare(folder,tag,2))
