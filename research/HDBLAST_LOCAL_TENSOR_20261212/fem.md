### Independent finite-element check

For the axial $j=2$ channel, [fem.py](fem.py) solves the cap problem directly in the weak formulation. It uses uniform linear elements with zero values at both endpoints. Write $U_n=\sin^3 r\,C^3_{n-3}(\cos r)/\sqrt{h_n}$, $h_n=\pi(n^2-1)(n^2-4)/128$. For the interior hat functions $v_i$ form
$$
K_{ij}=\int_0^\chi \left[v_i'v_j'+(6\csc^2r-1)v_iv_j\right]dr,\qquad
F_{in}=\sqrt{n^2-1}\int_0^\chi v_i U_n\,dr .
$$
Solve $KX=F$ by banded Cholesky and diagonalize $F^\top X$. This discretizes the variational problem without constructing a Green function. The potential and loads use four Gauss–Legendre nodes per element. No singular endpoint is sampled. The radial polynomials come from a three-term recurrence.

| Intervals | Largest eigenvalue |
| ---: | ---: |
| 2,000 | $9.4511719401\times 10^{-6}$ |
| 4,000 | $9.4511785214\times 10^{-6}$ |
| 8,000 | $9.4511801668\times 10^{-6}$ |
| 16,000 | $9.4511805781\times 10^{-6}$ |

At 16,000 intervals, using eight nodes per element changes the result by less than $3\times10^{-16}$ in absolute value. The last two grid differences have ratio close to four. Quadratic extrapolation gives approximately $9.45118072\times10^{-6}$. These are numerical checks of the reduced problem. They do not certify a continuum enclosure or validate the underlying tensor reduction.
