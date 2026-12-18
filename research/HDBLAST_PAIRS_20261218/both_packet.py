"""Flux estimates at a fixed energy and for a uniform incident packet."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from together import run, np
from scipy.special import roots_legendre
import csv


def calc(m,n,order,case="both"):
    J = {"cubic_width": .08/3, "line_wide": .24}.get(case,.08)
    x,w=roots_legendre(order)
    result=[]
    for t in x:
        values=dict(run(J,m,n,5.+t*.001,cubic=case.startswith("cubic"),energy=True))
        result.append(list(values.values()))
    y=np.array(result)
    flat=np.tensordot(w*.5,y,axes=1)
    return np.c_[list(values.keys()),flat],np.c_[list(values.keys()),y[order//2]]


def main():
    k=int(sys.argv[1])
    if not __debug__:
        raise RuntimeError("Enable assertions")
    case=sys.argv[2]
    assert case in ("both","line_wide","cubic_width","cubic_bond") and 0<=k<=2
    grid=[(14,10,3),(17,12,5),(20,14,7)][k]
    if case in ("cubic_bond","line_wide"):
        grid=[(10,16,3),(12,21,5),(14,26,7)][k]
    for label,y in zip(("packet","single"),calc(*grid,case)):
        with open(f"{case}_{label}_energy{k}.csv","w") as f:
            out=csv.writer(f,lineterminator="\n")
            out.writerow(["gap","kinetic_A","kinetic_B","released","source_gain"])
            out.writerows(y[:,[0,9,10,11,12]])
        y=y[:,:9]
        assert np.max(abs(y[:,1:].sum(axis=1)-1.)) < 1.e-9
        assert np.min(y[:,1:])>0
        with open(f"{case}_{label}{k}.csv","w") as f:
            out=csv.writer(f,lineterminator="\n")
            out.writerow(["gap","R0","RA","RB","RAB","T0","TA","TB","TAB"])
            out.writerows(y)
        print(label,"Joint conversion probability summed over source directions",y[:,4]+y[:,8])


if __name__=='__main__':
    main()
