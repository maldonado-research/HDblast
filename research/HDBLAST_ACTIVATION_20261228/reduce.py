"""Assemble archived data tables from temporary forward and adjoint arrays."""
from pathlib import Path
import numpy as np
import sys,csv,shutil
sys.path.insert(0,str(Path(__file__).resolve().parent))
from grazing import write,cubic,roots,event,valley
from decision import settings
root=Path(__file__).resolve().parent
grid=['160_512_1','320_128_1','320_256_1','320_512_1','320_512_2','320_1024_2','640_512_1']
cases={'320_512_1':'A_nominal B_fold B_lower B_middle B_upper B_nominal',
       '320_128_1':'B_fold B_nominal B_middle','320_256_1':'B_fold B_nominal',
       '640_512_1':'B_fold B_nominal B_middle'}
def moment(g,first):
    n=np.arange(1.,g.shape[1]+1)
    s=(g[0]**2+g[1]**2)/(4*n**2)
    b=g[2]/n**2
    V=2*n**2@s
    skew=4*n**2@(s*b)/V**1.5
    excess=n**2@(16*s*s+8*s*b*b)/V**2
    return dict(sd=V**.5,skew='' if first else skew,excess='' if first else excess)
def table(folder):
    grads=[]
    moments=[]
    for key,suite in cases.items():
        c,m,f=map(int,key.split('_'))
        for label in suite.split():
            tag=f'{label}_{key}'
            a=np.load(folder/f'run_{tag}.npz')
            y,d=a['y'],a['dt']
            meta=dict(src=label[0],case=label[2:],cells=c,modes=m,refine=f,r=float(a['r']))
            G=np.load(folder/f'grad_{tag}.npy')
            if 'fold' in label:
                targets=[('minimum',valley(y,d)[2])]
            else:
                targets=[(f'R{i+1}',event(y,d,q)['R']) for i,q in enumerate(roots(cubic(y,d)))]
            targets.append(('E',y[-1,10]))
            for i,((name,val),g) in enumerate(zip(targets,G,strict=True)):
                out=dict(**meta,i=i,quantity=name)
                moments.append(dict(**out,value=val,**moment(g,name=='R1')))
                for n,(x,b,t) in enumerate(g.T,1):
                    grads.append(dict(**out,n=n,gx=x,gy=b,gN=t))
            if targets[0][0]=='R1':
                signs=(-1)**(np.arange(len(G)-1)+1)
                width=signs@np.array([v for key0,v in targets[:-1]])
                h=(signs@G[:-1].reshape(len(signs),-1)).reshape(3,m)
                moments.append(dict(**meta,i=-1,quantity='active',value=width,**moment(h,False)))
    write(root/'derivatives.csv',grads)
    write(root/'moments.csv',moments)

def events(folder):
    result=[]
    history=[]
    for c in [320,640]:
        for label in ['A_nominal','B_nominal','B_lower','B_middle','B_upper']:
            src,case=label.split('_')
            a=np.load(folder/f'{label}_{c}_512.npz')
            y,d=a['y'],a['dt']
            for j,q in enumerate(roots(cubic(y,d)),1):
                e=event(y,d,q)
                result.append(dict(src=src,case=case,cells=c,index=j,**e))
            if c==320:
                for t,row in zip(np.r_[0,np.cumsum(d)],y,strict=True):
                    history.append(dict(src=src,case=case,u=t,R=row[0],X=row[9],E=row[10],k=row[1]))
    write(root/'events.csv',result)
    write(root/'paths.csv',history)

def assemble(folder):
    def read(p):return list(csv.DictReader((folder/p).read_text().splitlines()))
    folds=[]
    scans=[]
    for key in grid:
        z,=read(f'fold_{key}.csv')
        folds.append(z)
        for x in read(f'scan_{key}.csv'):
            scans.append(dict(cells=z['cells'],modes=z['modes'],refine=z['refine'],**x))
    write(root/'fold.csv',folds)
    write(root/'scan.csv',scans)
    for name in ['pairs_320_512_1.csv','probes.csv',*(f'{t}_{s}.csv' for s in settings for t in ('phases','release'))]:
        shutil.copyfile(folder/name,root/name)
    events(folder)
    table(folder)
if __name__=='__main__':
    assemble(Path(sys.argv[1]))
