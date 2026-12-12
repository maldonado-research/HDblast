"""Recover the Cloud 8 populations. Instrumentation adds output only."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from scipy.special import roots_laguerre

ROOT=Path(__file__).resolve().parent
BASE=ROOT/'base'
spec=importlib.util.spec_from_file_location('cloud8',BASE/'run.py')
prev=importlib.util.module_from_spec(spec)
spec.loader.exec_module(prev)


def compile_to(d):
    src=(BASE/'model.cpp').read_text()
    insert='''    ofstream save("population.txt");
    save<<setprecision(17);
    for(auto h:m.pop)save<<h.born<<" "<<h.l2<<" "<<h.w<<"\\n";
'''
    assert src.count('    cerr<<setprecision')==1
    (d/'seed.cpp').write_text('#include <fstream>\n'+src.replace(
        '    cerr<<setprecision',insert+'    cerr<<setprecision'))
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-math-errno',
                    d/'seed.cpp','-o',d/'seed'],check=True)


def extract(d,pulse,step=12,n=16384,order=6,archive=None):
    opts=dict(pulse=pulse,n=n,step=step,order=order)
    arr,stats=prev.run(d/'seed',**opts)
    result=prev.stats(arr,stats,opts)
    if archive:
        result['options'].pop('order')
        prev.check(f'fresh{pulse}-{n}',result,archive['runs'][f'fresh{pulse}-{n}'])
    end=result['end']
    rows=np.loadtxt(d/'population.txt')
    node,weight=roots_laguerre(order)
    block=rows.reshape(-1,order,3)
    birth=block[:,0,0]
    y=block[:,0,1]*np.pi/node[0]
    count=block[:,:,2].sum(axis=1)
    np.testing.assert_allclose(block[:,:,1],np.outer(y/np.pi,node),rtol=1e-13)
    np.testing.assert_allclose(block[:,:,2],np.outer(count,weight),rtol=1e-13)
    np.testing.assert_allclose(block[:,:,0],np.tile(birth[:,None],(1,order)))
    assert np.all(np.diff(birth)>0) and np.all(count>0)
    assert end['potential']>birth[-1] and result['kind']=='zero'
    assert abs(count.sum()/2-end['pairs'])<1e-18
    c=prev.DOC['inputs'][f'{pulse}-{n}']
    initial=dict(end,alpha=end['a']/c['crossings']['contact']['a'],
                 B=c['B'],rate=prev.RATE,mu=prev.MU,a0=c['crossings']['contact']['a'])
    return np.column_stack([birth,y,count]),initial,arr


if __name__=='__main__':
    import os
    sys.path.insert(0,str(ROOT))
    from spectrum import make_envelope
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        compile_to(d)
        os.chdir(d)
        archive=json.loads((BASE/'runs.json').read_text())
        for i in (0,1):
            births,initial,arr=extract(d,i,archive=archive)
            bounds=make_envelope(arr)
            limits=ROOT/f'lower{i}.json'
            if '--write' in sys.argv:
                limits.write_text(json.dumps(bounds).replace('], [','],\n[')+'\n')
                np.save(ROOT/f'birth{i}.npy',births)
                (ROOT/f'zero{i}.json').write_text(json.dumps(initial,indent=2)+'\n')
            stored=json.loads(limits.read_text())
            if len(bounds)!=len(stored) or any(x!=t or not (0<y<=v*1.001)
                    for (x,v),(t,y) in zip(bounds,stored)):
                raise ArithmeticError('drive envelope')
            ref=json.loads((ROOT/f'zero{i}.json').read_text())
            for key in ref:
                np.testing.assert_allclose(initial[key],ref[key],rtol=3e-7,atol=5e-12)
            np.testing.assert_allclose(births,np.load(ROOT/f'birth{i}.npy'),rtol=1e-6,atol=1e-45)
            print('Verified pulse',i,len(births),'birth times at zero',initial['s'])
