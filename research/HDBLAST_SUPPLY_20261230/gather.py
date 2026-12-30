"""Combine solver outputs into the study tables. No solver dependencies."""
import csv, sys
from pathlib import Path
from math import sqrt,hypot

tags=('pilot','time','mesh','middle','shift')
cases=('disabled','centered','offset')

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def save(path,data):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(data)

def gather(folder,out,tags=tags):
    merged={k:[] for k in ('wall','passes','results','path','moments')}
    for tag in tags:
        for case in cases:
            key=tag+'_'+case
            def rows(k):
                return read(folder/(key+'_'+k+'.csv'))
            merged['wall']+=rows('wall')
            merged['passes']+=rows('passes')
            path=rows('path')
            merged['path']+=[dict(run=key,**r) for r in path]
            r=rows('result')[0]
            m=rows('moments')
            coherent=0.
            for z in m:
                n,Q,P,C=map(float,(z[k] for k in ('n','Q','P','C')))
                z['squeezing']=hypot(P-n*n*Q,2*n*C)/(P+n*n*Q)
                z['recoverable']=n*n*((P+n*n*Q)/2-n*sqrt(P*Q-C*C))
                coherent+=z['recoverable']
            merged['moments']+=m
            r['recoverable']=coherent
            r['readAt']=float(merged['wall'][-1]['eta'])+float(path[-1]['t'])
            merged['results'].append(r)
    if (folder/'seed/seed.csv').is_file():
        merged['seed']=read(folder/'seed/seed.csv')
    if (folder/'time_share.csv').is_file():
        merged['share']=[r for g in ('pilot','time','middle','shift') for r in read(folder/(g+'_share.csv'))]
    out.mkdir(exist_ok=True,parents=True)
    for name,table in merged.items():
        save(out/(name+'.csv'),table)
    return merged

if __name__=='__main__':
    if len(sys.argv)!=3:
        raise SystemExit('python3 -IB gather.py CACHE OUTPUT')
    gather(Path(sys.argv[1]),Path(sys.argv[2]))
