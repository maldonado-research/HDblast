"""Compare the isolated residual edge with fixed test energies."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from checks import F,L,DELTA,check,segment,add,block,index,eliminate


def count(E,J,direction,sites=9):
    check(E<=F('5.02') and 0<=J<F('.1') and direction in (-1,1))
    b=6-E
    n=sites+1
    def form(active):
        w=[[F(0)]*n for _ in range(n)]
        w[0][0]=20*b
        for k in range(1,n):
            w[k][k]=20*(b-DELTA+2*J)
            if k>=2:
                w[k][k-1]=w[k-1][k]=-20*J
        if active:
            w[0][1]=w[1][0]=F(-20)
        if direction<0:
            w[-1][-1]-=20*J
        return segment(w,L,direction)
    zero,x,y=form(False)
    check(zero==0)
    if direction<0:
        extra,exterior=eliminate(block(x,y,x),n,direction)
        check(extra==0)
    else:
        exterior=x
    neg,x,y=form(True)
    face=add(x,exterior)
    return neg+index(block(face,y,face),direction)


def bracket(E):
    a,d=0,10**12
    while d-a>1:
        i=(a+d)//2
        if count(E,F(i,10**13),1)>0:
            a=i
        else:
            d=i
    while count(E,F(d,10**13),-1)>0:
        d+=1
    print(float(E),a,d,flush=True)
    return a,d


if __name__=="__main__":
    for E in ('4.98','4.999','5','5.001','5.02'):
        bracket(F(E))
