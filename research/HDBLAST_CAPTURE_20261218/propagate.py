"""Separate numerical time test by a periodic momentum grid and matrix exponentials."""
from math import sqrt
from itertools import combinations_with_replacement
from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.sparse import diags, csr_matrix, bmat
from scipy.sparse.linalg import expm_multiply


def simulate(n, detuning):
    modes = np.arange(n//2+1)
    x=np.cos(modes*2*np.pi/n)
    weight=np.full_like(x,2/n)
    weight[[0,-1]]=1/n
    mean,w=[],[]
    for i,j,k in combinations_with_replacement(modes,3):
        multiplicity = 1 if i==k else 3 if (i==j or j==k) else 6
        mean.append((x[i]+x[j]+x[k])/3)
        w.append(weight[i]*weight[j]*weight[k]*multiplicity)
    z=np.array(mean)
    assert abs(sum(w)-1)<1.e-12
    band=diags(.48*(1-z))
    zeros=np.zeros_like(z)
    g=sqrt(.06)
    V=csr_matrix(g*np.array([np.r_[np.sqrt((1+z)*w),zeros],
                              np.r_[zeros,np.sqrt((1-z)*w)]]))
    block=csr_matrix([[.125,detuning],[detuning,.125]])
    bath=bmat([[band,None],[None,band]],format='csr')
    H=bmat([[block,V],[V.T,bath]],format='csr')
    state=np.zeros(H.shape[0],complex)
    state[1]=1.
    traj=expm_multiply(-1j*H,state,start=0,stop=100,num=101,endpoint=True)
    assert np.max(abs(np.linalg.norm(traj,axis=1)-1)) < 1.e-11
    return np.sum(abs(traj[:,:2])**2,axis=1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    data=np.loadtxt(Path(__file__).with_name('times.csv'),delimiter=',',skiprows=1)
    for shift,col in [(0.,1),(.00125,3)]:
        for n in [24,32,48]:
            out=simulate(n,shift)
            diff=np.max(abs(out-data[:,col]))
            print('h, N, S(100), max difference',shift,n,out[-1],diff)
        assert diff<2.e-11
