"""Interval binomial tests using the probability enclosures of bins.py."""
from math import comb
from mpmath import iv

iv.dps=50
F=iv.mpf


def upwards(n,p,k):
    """Enclose P(X>=k), k above mode. Stop using a geometric majorant."""
    assert 0<k<n and k>(n+1)*p
    term=F(comb(n,k))*p**k*(1-p)**(n-k)
    total=term
    while k<n:
        ratio=(n-k)*p/((k+1)*(1-p))
        assert 0<ratio<1
        term=term*ratio
        if term/(1-ratio)<F("1e-20"):
            return total+F([0,"1e-20"])
        total+=term
        k+=1
    return total


def trial(label,n,lo,hi,k,lower=False):
    p,q=F(lo),F(hi)
    if lower:
        # Ensure the count cutoff really minimizes equal-prior risk
        # for these most separated probabilities.
        slope=iv.ln(q/p)
        offset=iv.ln((1-p)/(1-q))
        assert k-1<n*offset/(offset+slope)<k
    left=upwards(n,p,k)
    right=upwards(n,1-q,n+1-k)
    risk=(left+right)/2
    if lower:
        assert risk>F(".05")
    else:
        assert left<F(".05") and right<F(".05")
    print(label,n,k,"lower" if lower else "upper",
          "errors",float(left.mid),float(right.mid),"average",float(risk.mid))


if __name__=="__main__":
    # Numbers rounded outwards from the intervals verified in bins.py.
    trial("bands",15500,".309598",".321858",4894,True)
    trial("bands",15800,".309619",".321849",4989)
    trial("bands with bounded errors",150000,".313726",".317729",47359)
    trial("rare",3900000,".00003673976",".00004743990",164,True)
    trial("rare",4100000,".00003676293",".00004743216",172)
