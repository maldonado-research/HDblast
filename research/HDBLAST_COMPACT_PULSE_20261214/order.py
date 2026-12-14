"""Common prescribed placement giving two strictly opposite angular orderings."""
from fractions import Fraction as F

# All quantities below are exact rational numbers.
SHIFT=F('.03000000214')
TIMES=(F('.036'),F('.096'))

def run(table,fronts):
    e1,e2=fronts.START
    bias=SHIFT-(e2-e1)
    assert bias==F(214,10**11)
    out=[]
    for key,group in table.archive().items():
        row=dict(zip(table.KEY,key))
        for label,f in zip(('first','last'),TIMES):
            a=fronts.gain(table,group,e1,f)
            b=fronts.gain(table,group,e2,f)
            # X_early - X_late. The common cap radius cancels.
            table.put(row,label,(a[0]-b[1]-bias,a[1]-b[0]-bias))
        assert row['first_max']< -540000 and row['last_min']>540000
        out.append(row)
    assert max(r['first_max'] for r in out)==-547109
    assert min(r['last_min'] for r in out)==543229
    # Position-dependent shell control for the unshifted contrast.
    # expm1(x) >= x and expm1(x) <= x exp(x) for x>=0.
    low,high=F('0.0000015'),F('0.000015')
    area=(e2-e1)*(fronts.END[1]-fronts.END[0])
    assert area*low/(1-low*fronts.END[1]) < F(1890299,10**15)
    assert area*high > F(17717651,10**15)
    return out
