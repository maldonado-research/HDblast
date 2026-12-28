"""Exact polynomial checks for simultaneous degree-seven and degree-five maps."""
from math import comb
from itertools import product

if not __debug__:
    raise SystemExit('Run with assertions enabled')

# Row lists of (column, coefficient), indexed from zero.
A = [[(4,7)], [(0,7),(5,-49)], [(1,-21)], [(2,35)],
     [(3,-35)], [(4,21)], [(0,-49),(5,-7)], [(1,7)]]
B = [[(1,-2)], [(2,-2)], [(3,6)], [(0,-4),(4,10)],
     [(1,-10),(5,4)], [(2,-6)], [(3,2)], [(4,2)]]
axes = range(4)
indices = list(product(range(8), repeat=2))


def add(out, p, scale=1):
    for e,v in p.items():
        x = out.get(e,0)+scale*v
        if x:
            out[e] = x
        else:
            out.pop(e,None)
    return out


def mul(p, q):
    result = {}
    for e,w in p.items():
        for f,v in q.items():
            g = tuple(u+t for u,t in zip(e,f))
            result[g] = result.get(g,0)+w*v
    return {g:c for g,c in result.items() if c}


def diff(p, i):
    out = {}
    for e,w in p.items():
        if e[i]:
            h = list(e)
            h[i] -= 1
            out[tuple(h)] = e[i]*w
    return out


def conjugate(p):
    return {(d,c,b,a): (-1)**(b+c)*w for (a,b,c,d),w in p.items()}


def P(k,i,j):
    # Coefficient of t^i in (a+ct)^(k-j)(b+dt)^j.
    return {(k-j-u,j-i+u,u,i-u): comb(k-j,u)*comb(j,i-u)
            for u in range(k-j+1) if 0<=i-u<=j}


def degree_five(i,j):
    out = {}
    for m,v in A[i]:
        for n,w in B[j]:
            add(out,P(5,m,n),v*w)
    return out


def dot(p, q):
    # Cleared denominators, excluding each map's overall normalization.
    out = {}
    for i,j in indices:
        weight = (105//comb(7,i))*(105//comb(7,j))
        assert weight*comb(7,i)*comb(7,j)==105**2
        add(out,mul(conjugate(p[i,j]),q[i,j]),weight)
    return out


def bilinear(p, q):
    # Complex-linear extension of the real inner product, valid after derivatives.
    out = {}
    for i,j in indices:
        weight = (-1)**(i+j)*(105//comb(7,i))*(105//comb(7,j))
        add(out,mul(p[7-i,7-j],q[i,j]),weight)
    return out


h = [{(0,0,0,0):1},{(1,0,0,1):1,(0,1,1,0):-1}]
for _ in range(6):
    h.append(mul(h[-1],h[1]))


def check(p, degree, norm):
    assert any(p.values())
    for i,j in indices:
        s = p[i,j]
        assert all(sum(e)==degree for e in s)
        assert conjugate(s)==add({},p[7-i,7-j],(-1)**(i+j))
        assert diff(diff(s,0),3)==diff(diff(s,1),2)
    assert dot(p,p)==bilinear(p,p)==add({},h[degree],105**2*norm)
    grad = [{ij:diff(s,k) for ij,s in p.items()} for k in axes]
    lam = degree*(degree+2)
    for i,j in product(axes,repeat=2):
        # 12 * gram = 2*lam*h_ij*h^(d-1)+(3*d^2-lam)*h_i*h_j*h^(d-2)
        a,b = diff(h[1],i),diff(h[1],j)
        target = add({},mul(diff(a,j),h[degree-1]),2*lam)
        add(target,mul(mul(a,b),h[degree-2]),3*degree**2-lam)
        assert add({},bilinear(grad[i],grad[j]),12)==add({},target,105**2*norm)
    print('Degree',degree,'real form, Laplacian, norm and 16 gradient products checked')
    return [p,*grad]


N = check({(i,j):add({},P(7,i,j),comb(7,j)) for i,j in indices},7,8)
X = check({(i,j):degree_five(i,j) for i,j in indices},5,1440)
for p,q in product(N,X):
    assert not bilinear(p,q)
print('All 25 mixed contractions vanish identically')
