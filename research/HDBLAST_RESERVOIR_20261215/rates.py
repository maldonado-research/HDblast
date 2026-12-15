"""Independent assembly of the finite-reservoir rate matrices."""
from pathlib import Path
from runpy import run_path
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.csgraph import connected_components

graph = run_path(str(Path(__file__).resolve().parents[1]/"HDBLAST_TRANSFER_20261215"/"grid.py"))
states, C, S = graph['graph']('B')
energies, counts, delta = graph['measurements']('B', 1.)
observables = np.array([counts[1], energies[1:].sum(axis=0),
                        energies[0,0]-energies[0], delta])
assert max(abs(observables[1]-observables[2]-delta)) < 1e-12


def build(budget, alpha, scattering, rule):
    """Use the initial connected component. Column j is the source."""
    weight = np.maximum(0., budget-delta)**alpha
    assert budget>0 and alpha>0 and weight[0]>0
    support = np.flatnonzero(weight>0.)
    full = C+S if scattering else C
    reduced = full[support,:][:,support]
    label = connected_components(reduced, directed=False)[1]
    keep = support[label==label[0]]
    w = weight[keep]
    assert keep[0]==0 and len(w)>0
    rates=[]
    for edges in [C,S if scattering else csr_matrix(S.shape)]:
        v=edges[keep,:][:,keep].tocoo()
        i,j=v.row,v.col
        base=2*v.data**2/(1+(delta[keep[i]]-delta[keep[j]])**2)
        if rule=='metropolis':
            factor=np.minimum(1.,w[i]/w[j])
        elif rule=='barker':
            factor=2*w[i]/(w[i]+w[j])
        else:
            raise ValueError(rule)
        r=csr_matrix((base*factor,(i,j)),shape=v.shape)
        r=r-diags(np.asarray(r.sum(axis=0)).ravel())
        flux=(r@diags(w)).toarray()
        assert np.allclose(flux,flux.T,rtol=1e-12,atol=1e-13)
        rates.append(r)
    generator=sum(rates)
    eq=w/w.sum()
    assert np.linalg.norm(generator@eq,1)<1e-12
    assert max(abs(np.asarray(generator.sum(axis=0)).ravel()))<1e-12
    return keep, eq, rates
