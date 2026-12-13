# Separating the early electric response from its memory

**Only a small remainder of the electric work is left after removing a term proportional to the final electric energy.** In the coupled history calculation this remainder has absolute value below 0.0024% of that energy. The bound allows either sign.

Use the [history estimates](history.md) and their notation through $T=20000$, including both prescribed signals, their two resolutions, permitted spatial placements and the specified contact graphs. The argument also covers the [change of reference scale](sensitivity.md) and [static calibration](calibration.md) wherever the same estimates hold. In particular use $.023\le Z_E,Z_m\le.04$ in the electric and mass subtractions respectively, $.9997\le1+\chi\le1.001724$ where $\chi=G(0)-Z_E$, and the following bounds from those estimates:
$$
 \|x\|_\infty<X=3.85\times10^{-18},\qquad
 \|y'\|_1<4.5\times10^{-15},\qquad |y(T)|>1.2\times10^{-15}.
$$
All time norms below are on $[0,T]$ in conformal time. Put $F=(g-c)x$ and $\epsilon_J=\mathcal J-S*y'$. The exact wave equation and the current primitive take the form
$$
 (1-Z_E)y'=F-\epsilon_J-S*y',\qquad
 e(\eta)=\int_0^\eta\widetilde{\mathcal J}\,ds-\chi y(\eta)
 =-G*y'+u_e.
$$
Here $\|\epsilon_J\|_\infty<9\times10^{-21}$, $\|u_e\|_\infty<2.2\times10^{-21}$, $\|S\|_1\le.18$, $\|G\|_1\le.063$.

## The force varies slowly

Use $|g|<.11$, $c_*=\|c\|\le5.65\times10^{-9}$, $|H|<.00067$, $|u|<.0095$. Since $y(0)=0$, $|y|\le\|y'\|_1$. In proper time the scalar equation gives
$$
 |\dot u|\le2(151)(1.72)+(151^2+3|H|)|u|+30+10^{-46}<800.
$$
Here $|V_\phi|\le63.6(4/9)<30$ for $|\phi|\le.0004$ in the archived potential, and $\epsilon B|x\cdot y|/\alpha^4<10^{-46}$ by the field bounds. Thus $g'=B\alpha^2(\dot u+Hu)/\lambda^2$ and $x'=cy$ imply
$$
 |F(0)|\le c_*|x_0|<3\times10^{-26},\qquad
 \|F'\|_\infty\le\frac B{\lambda^2}(800+.00067\cdot.0095)X
 +(.11+c_*)c_*\|y'\|_1<8.3\times10^{-23}.
$$

## Integrate the cosine kernel first

Write $L(\tau)=\int_0^\tau G(s)ds$. In the variable $w=\sqrt{r^2+\mu^2}$, with $z=r/w$,
$$
 L(\tau)=\kappa\int_\mu^{\sqrt{K^2+\mu^2}}
  \frac{z(1-z^2/3)}{4w^2}\sin(2w\tau)\,dw.
$$
Direct integration of the majorant gives $|L|<.005$ since $\kappa/(4\mu)<.005$. The nonnegative weight has just one maximum. In $z$ its derivative has the sign of $1-4z^2+5z^4/3$, which decreases through zero on $[0,1]$. Its maximum value is at most $1/(4\mu^2)<3.2$. Integration by parts therefore gives $|L|\le3.2\kappa/\tau$, including the two endpoints and the total variation of the weight. Splitting at time 4 gives $\|L\|_1<.16$.

Convolve the wave equation with $G$. The scalar kernels $G,S$ commute by Fubini's theorem, and $G*F=L F(0)+L*F'$. Consequently
$$
 (1-Z_E-\|S\|_1)\|G*y'\|_\infty
 \le\|L\|_\infty|F(0)|+\|L\|_1\|F'\|_\infty+\|G\|_1\|\epsilon_J\|_\infty.
$$
This gives $\|G*y'\|_\infty<7.5\times10^{-22}$ and $\|e\|_\infty<3\times10^{-21}$. The calculation needs no bound on a time derivative of the current error.

## What remains of the work

With $E_{\rm el}=|y(T)|^2/2$ and $\mathscr W=\int_0^T y\cdot\widetilde{\mathcal J}\,d\eta$, integration by parts now gives
$$
 \frac{|\mathscr W-\chi E_{\rm el}|}{E_{\rm el}}
 \le 2\|e\|_\infty\left(\frac1{|y(T)|}+\frac{\|y'\|_1}{|y(T)|^2}\right)
 <.000024 .
$$
The [checker](refine.py) verifies these margins. The coefficient $\chi$ depends on the subtraction. Neither this term nor the remainder directly measures heat.
