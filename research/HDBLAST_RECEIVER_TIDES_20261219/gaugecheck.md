# A check directly on the moving graph

[Overview](README.md) · [Receiver equations](wall.md) · [Check program](gaugecheck.py)

Run `OPENBLAS_NUM_THREADS=1 python3 -I -B gaugecheck.py` with NumPy. The program generates wall traces for the refinement study and the material comparisons. To check saved traces without executing the evolution code, use `python3 -I -B gaugecheck.py --ell 2 file.npz`. These tests use a second calculation of the geometry and balance laws on the same numerical solution. They cannot detect all shared assumptions or supply rigorous error bounds.

## Geometry

Use the scalar representative $Y=\sin((\ell+1)\chi)/\sin\chi$. Insert a small imaginary multiple of the perturbation and extract its linear coefficient from the imaginary part. Evaluate the metric and its derivatives on the displaced graph $x=X(u)+D(u)Y$. Normalize the gradient of $x-X-DY$ and compute the second form by projecting the covariant second derivatives of the embedding onto minus this normal. This checks all components of Israel matching, including the spatial stress $\Pi Y_{ij}^{\rm TF}/3$ when present.

Write the induced metric as $g_{AB}dX^A dX^B+S^2d\Omega_2^2$ with $X^A=(u,\chi)$. Let $P=\Box_g S/S$, $Q=(1-|\nabla S|_g^2)/S^2$ and $R_2$ be the scalar curvature of $g$. Warped-product curvature gives
$$
 R^{(4)}=R_2-4P+2Q,\qquad
 \mathcal E_{\chi}-\mathcal E_{\rm azimuth}=-R_2/4-P/2-Q/2 .
$$
The latter difference of electric Weyl eigenvalues should equal $E_4(Y''-\cot\chi\,Y')/r^2$. The scalar is checked against the normal Gauss constraint. Integrating the induced lapse gives geodesic age to first order. On a level set of that age the code recomputes the three-curvature, deposited density and radiation momentum. For the four-curvature clock correction alone it differentiates the background Gauss expression to avoid taking three numerical derivatives of the metric.

## Integrated conservation

Let $V=\sqrt{-\det g}\,S^2$, $T$ denote incident dust on one face and $Q^a{}_b$ here denote the surface radiation stress. Its mixed-index conservation law integrated in $u$ uses
$$
 \partial_u(V Q^u{}_b)
 =V\left(2 T_{nb}+\tfrac12 Q^{ac}\partial_b \gamma_{ac}\right)
 -\partial_\chi(V Q^\chi{}_b),\qquad b=u,\chi .
$$
The contraction uses the entire four-metric $\gamma$, including the azimuthal pressures. The code uses Fourier differentiation in polar angle and polynomial integration of the time records. Energy and momentum residuals are divided by the volume factor and background coordinate length for the lower index. The momentum test remains regular at zero density.

For degree two and unit marker rate with a perfect fluid, the peak Gauss discrepancy falls from about $8.1\times10^{-4}$ at 15 nodes to $1.7\times10^{-8}$ at 23 and $8.9\times10^{-11}$ at 29. It rises to about $3.2\times10^{-10}$ at 35. Differentiation amplifies numerical noise. The controls include an exact pure-tension wall in anti-de Sitter space subject to radial and angular coordinate changes, and an inconsistent incident flux that must fail both energy balance and Gauss.
