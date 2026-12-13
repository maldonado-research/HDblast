"""Cross-check independent calculations, signs and truncation sensitivity."""
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def need(ok,context):
    if not ok:raise ArithmeticError(context)


def read(name):
    return json.loads((ROOT/(name+'.json')).read_text())


if __name__=='__main__':
    r,a,b,o=map(read,['results','release','response','previous/reference'])
    need((len(r),len(a))==(54,44),'survey coverage')
    parent=mesh=linear=restart=space=time=0.
    for i in ('0','1'):
        for old,new in [('forget','cells'),('shape24','widefull')]:
            for col,v in o[old+i].items():
                parent=max(parent,abs(v-r[new+i]['end'][col]))
        for k,kind in enumerate(['same','apart']):
            key=kind+i
            run=r['main'+key]
            sign=2*k-1
            need(.6187<run['peakResidual']<.6191,key)
            for event,s in [('early','470400'),('end','525600')]:
                value=run['checkpoints'][s]['K3']
                need(sign*value>0,key)
                linear=max(linear,abs(b[i]['nominal'][s]['K'+str(k)]/value-1))
                for p in ('','time','mid','width','space','trans','input'):
                    mesh=max(mesh,abs(r[p+key]['checkpoints'][s]['K3']/value-1))
                restart=max(restart,abs(a['two'+key][event]['K3']/value-1))
                for p in ('three','four','ref','half','dense','denseB'):
                    need(a[p+key][event]['K3']>0,p+key)
            for p in ('seven','sevenB','sevenC','sevenT'):
                need(a[p+key]['end']['K3']*sign<0,p+key)
            ref=a['sevenB'+key]['end']['K3']
            space=max(space,abs(a['sevenC'+key]['end']['K3']/ref-1))
            time=max(time,abs(a['sevenT'+key]['end']['K3']/ref-1))
    print('Parent absolute, primary variants, linear, restart',parent,mesh,linear,restart)
    print('Seven components, relative to B, C and T',space,time)
    need(parent<3.5e-13 and mesh<1.41e-4 and linear<2.6e-5 and restart<2e-4,'controls')
    need(.11<space<.13 and time<.01,'sensitivity')
