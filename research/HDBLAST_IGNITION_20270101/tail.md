# Can radiation stay dominant between samples?

[Main study](README.md) · [Evolution](model.md) · [Numerical comparison](audit.md) · [Check the inequalities](tail.py)

**Yes, conditionally on the state at $t_c=500$ and continued use of the same homogeneous equations.** For the reference pulse $A=0.552$, $f=0.05$, the following bound gives at least another 59 e-folds with $2r/E>0.999999$ and $|\Omega_K|<0.01$. This is a mathematical continuation with a radiation fluid, no change of particle content, no ordinary matter and no new flux. It cannot represent the whole subsequent history of our universe.

## An open set of initial data

Take an expanding, constraint-satisfying state at $B=1$. Write $S=v^2/2+U$ for the field energy, $\rho=S+r$, $k=R^{-2}$, $u=mk^2$ and $E=2\rho+\rho^2+u$. Assume

$$
 S_c<10^{-13},\qquad 10^{-6}< r_c<1.01\times10^{-6},\qquad
 k_c/(2r_c)<1.5\times10^{-54},\qquad 0\le u_c/(2r_c)<10^{-100}.
$$

These inequalities have margins in both integrations. In using the [recorded point](events.csv), set $H_c$ by the positive constraint root. The bounds below are analytic given these inequalities. Numerical convergence from the launch does not constitute a validated enclosure of the exact solution.

## Eliminate the oscillatory ambiguity

While expanding, $\dot S=-(3H+\Gamma)v^2\le0$, $\dot\rho=-H(3v^2+4r)\le0$ and $\dot u=-4Hu$. Thus $H\le\sqrt{E_c}<0.0015$, $\rho<1.011\times10^{-6}$ and $|z|=|\phi/f|<0.001$ since $U=0.1\tanh^2 z$. From $1-z^2\le\mathrm{sech}^2 z\le1$ and integrating to bound $|\tanh z|$, we get

$$
 2U\ge79\phi^2,\qquad \phi U_\phi\ge1.99U,\qquad |\phi v|\le S/\sqrt{79}.
$$

The field can momentarily stop dissipating at each turn. With $\beta=0.02$ and $\Gamma=0.05$, use instead

$$
 L=S+\beta\phi v+\tfrac12\beta\Gamma\phi^2,\qquad
 0.997S\le L\le1.003 S.
$$

Direct differentiation gives

$$
 \dot L=-(3H+\Gamma-\beta)v^2-\beta\phi U_\phi-3\beta H\phi v
 \le -(0.0398-3\beta\,0.0015/\sqrt{79})S\le-0.039 L .
$$

For $n=N-N_c$ measured from this cut and $\tau=t-t_c$, we have $r\ge r_c e^{-4n}$ and $4n\le0.006\tau$. Therefore

$$
 \frac{S}{r}\le1.01\times10^{-7}e^{-0.033\tau},\qquad
 \frac{E}{2r}=1+\frac Sr+\frac{\rho}{2}(1+S/r)+\frac{u}{2r}<\frac1{0.999999}.
$$

The last term cannot grow since $u=u_c e^{-4n}$. This argument bounds the whole oscillation, including its extrema.

## Existence through the stated interval

For $0\le n\le59$, $k/(2r)\le1.5\times10^{-54}e^{2n}=b(n)$. Hence $H^2=E-k\ge2r_c e^{-4n}(1-b(n))$ stays strictly positive, and $|\Omega_K|\le b(59)/(1-b(59))<0.01$. The fields stay bounded and the smooth equations continue. The positive lower bound on $H$ over this finite range ensures that the solution reaches $n=59$. No near-zero difference of numerical integrations was used to evolve the last 59 e-folds.

If the field fragments or dissipation turns off, the first inequality on $\dot L$ must be reconsidered. If matter appears, radiation need no longer dominate. These are physical limitations of the continuation.
