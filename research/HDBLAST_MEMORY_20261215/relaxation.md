# How long does a bath label survive?

[Study](README.md) · [Numerical checks](relaxation.py) · [Underlying grid](../HDBLAST_TRANSFER_20261215/grid.md)

A rare reset leaves the early signal nearly unchanged, yet changes the long-time distribution. Rapid resets give the fully mixed vertex process with an error bounded uniformly over **all** observation times. Both statements concern the finite classical population model with the prescribed reset rule.

## Two projections

Keep the initial connected component of grid B, mass 1, with scattering either off or on. It has 16 or 331 vertices respectively. For the system energy change $\delta_i$, set $D_i$ to the nearest integer to $n(1-\delta_i/20)^2$. Put $M=\sum_i D_i$. At label $a$, connect vertices $i,j$ whenever $a\le\min(D_i,D_j)$, with symmetric rate $b_{ij}=2|h_{ij}|^2/(1+4|h_{ij}|^2)$ for grid amplitude $h_{ij}$. Write $H$ for the positive Laplacian of these aligned layers.

Use ordinary Euclidean norms on the $M$ microstates. The columns of $U$ are indicators of vertices divided by $\sqrt{D_i}$. Those of $W$ are indicators of the connected components of **each layer** divided by the square roots of their sizes, including singletons. Define

$$
P=UU^*,\quad Q=I-P,\quad R=WW^*=\operatorname{proj}_{\ker H},\quad J=I-R.
$$

Uniform redrawing of the label in the current vertex, at Poisson rate $r$ including self-redraws, gives transition operator $F_r(t)=\exp[-t(H+rQ)]$. For $r>0$ the chain is connected through label 1, so its equilibrium is uniform on microstates, with vertex probabilities $D_i/M$. Initially $\rho_0=Ux$ with $x=e_0/\sqrt n$. For any microstate law $\rho$, the vertex probabilities are $\operatorname{diag}(\sqrt D) U^*\rho$. A vertex observable $O$ lifts to $Uy$ with $y_i=\sqrt{D_i}O_i$.

## Rapid resetting

The compression $C=U^*HU$ generates the fully mixed law $\operatorname{diag}(\sqrt D)e^{-Ct}x$, since its column rates in probability coordinates are $b_{ij}\min(1,D_j/D_i)$ from $i$ to $j$. Put $A=QHU$ and

$$
G=\int_0^\infty e^{-Cs} A^* A e^{-Cs}\,ds.
$$

The integral converges because $A$ kills $\sqrt D$. For $r>0$, uniformly in $t\ge0$,

$$
\left|y^*\left(U^* F_r(t) U-e^{-Ct}\right)x\right|
\le \frac{\sqrt{(y^*Gy)(x^*Gx)}}{r}.
$$

Indeed $z=F_r(t)Ux-Ue^{-Ct}x$ starts at zero and obeys $z'=-(H+rQ)z-Ae^{-Ct}x$. Taking its inner product with $z$, integrating and using $H\ge0$ gives $r\|Qz\|_{L^2(0,t)}\le\sqrt{x^*Gx}$. Since $(U^*z)'=-CU^*z-A^*Qz$, variation of constants and Cauchy–Schwarz give the displayed inequality.

With $\beta=\|H\|$, we have $A^*A\le\beta C$ and $G\le(\beta/2)I$ by integration. Also $G\sqrt D=0$. Thus the total variation distance of the two **vertex** laws satisfies

$$
d_{\rm TV}\le
\frac{\sqrt{M\|G\|\,x^*Gx}}{2r}
\le \frac{\beta\sqrt{M/n-1}}{4r}.
$$

Here the factor $\sqrt M/2$ converts a Euclidean error to total variation, and $\|x-\sqrt D/M\|^2=1/n-1/M$. The script solves $CG+GC=A^*A$ orthogonally to $\sqrt D$ and checks the residual.

## Rare resetting and the intermediate plateau

Coupling the process to its aligned version until the first redraw gives $d_{\rm TV}\le 1-e^{-rt}\le rt$. Let $h$ be the smallest positive eigenvalue of $H$. Once $ht$ is large but $rt$ is still small, the aligned plateau is $R\rho_0$, within vertex TV error

$$
rt+\tfrac12\sqrt{M/n-1}\,e^{-ht}.
$$

For the full crossover put $\tau=rt$. The following operator bound is uniform in time,

$$
\left\|F_r(t)-e^{-Ht}J-W e^{-\tau W^*QW}W^*\right\|\le \frac{3r}{2h}.
$$

To see this, decompose into $R,J$ blocks. On the $R,R$ block repeat the rapid-reset proof with slow operator $rQ$, embedding $W$ and fast damping $H\ge hJ$. The bound is $r/(2h)$ because $\|rQ\|=r$. For $JF_r R$, the damping on $J$ is at least $h$ and the drive is bounded by $r\|JQR\|\le r/2$. The last inequality follows from $(JQR)^*JQR=RQR-(RQR)^2$. The transpose block has the same bound $r/(2h)$. Finally Duhamel against $e^{-Ht}$ bounds $\|J(F_r-e^{-Ht})J\|$ by $r\int_0^t e^{-h(t-s)}ds\le r/h$. The largest row sum of these block bounds gives the claim. Both operators agree on the global constant, giving vertex TV error at most $3r\sqrt{M/n-1}/(4h)$.

Write $B=U^*W$ and $K=BB^*$. In the limit $r\downarrow0$ at fixed $\tau>0$ the vertex law becomes

$$
p_{\rm slow}(\tau)=\operatorname{diag}(\sqrt D) e^{-\tau(I-K)}Kx.
$$

This follows from $W^*QW=I-B^*B$ by moving $B$ through the exponential. At $\tau=0$ this formula extends continuously to the aligned plateau. The initial fast term in the operator bound is essential for recovering the initial law at $t=0$.

## Equilibration rates

Let $\eta=1-\lambda_2(K)$ with eigenvalues of $K$ in descending order. Then $\eta\ge D_{\min}/D_{\max}$. Indeed for vertex values $v_i$ of weighted mean zero, the first $D_{\min}$ layers are connected. The squared residual after component averaging is at least $D_{\min}\sum_i(v_i-\bar v)^2$ for the unweighted mean $\bar v$. This is at least $(D_{\min}/D_{\max})\sum_i D_i v_i^2$ by minimization over the center. The resulting Rayleigh quotient is that of $I-K$ on $\sqrt D^\perp$.

Let $c$ be the gap of $C$ and $\gamma_r$ the full gap at $r>0$. For these grids,

$$
\max\!\left\{\frac{h+r-\sqrt{(h+r)^2-4hr\eta}}{2},
\frac{cr}{r+\beta+c}\right\}
\le \gamma_r\le \min\{r\eta,c\}.
$$

For the first lower bound, $H+rQ\ge (h+r)I-hR-rP$. Off the global constant, the norm of $hR+rP$ is bounded by the larger eigenvalue of the two-by-two matrix with diagonal $h,r$ and off-diagonal $\sqrt{hr(1-\eta)}$. Factor the sum using the row operator $[\sqrt h R,\sqrt r P]$ and bound the off-diagonal block of its Gram matrix by $\sqrt{hr}\|RP\|$ on that subspace. For the second, a centered $v$ obeys

$$
c\|Pv\|^2\le (\|H^{1/2}v\|+\sqrt\beta\|Qv\|)^2
\le (1+\beta/r)\langle v,(H+rQ)v\rangle.
$$

Add the bound on $c\|Qv\|^2$. Testing on the two projection ranges gives the upper bounds by the common nonzero spectrum of $B^*B$ and $BB^*$ (there are at least two components). Hence $\gamma_r/r\to\eta$ for rare resets and $\gamma_r\to c$ for rapid resets.

The estimates can be made independent of resolution $n\ge16$. The [grid bounds](../HDBLAST_TRANSFER_20261215/grid_exact.py) give $-7<\delta_i<13$ and $\sum_j|h_{ij}|<5$. Thus $D_{\min}/D_{\max}>0.049$, $M/n<614$ and $\beta<5$ using $b_{ij}\le|h_{ij}|/2$. In particular the rapid-reset TV error is below $31.25/r$. Every nonzero squared amplitude is at least $1/1152$ from the integer edge weights, so $b_{ij}\ge1/578$ on edges. The range of a vector on a connected component is bounded by summing differences over a path of at most 330 edges. Cauchy–Schwarz and the variance bound by one quarter the squared range give $h\ge4/(578\cdot330\cdot331)$. These coarse bounds suffice for uniform limiting statements.

## Numerical results

Run `python3 -I -B relaxation.py` with NumPy and SciPy. The calculation groups identical layers isometrically using square roots of multiplicities. It compares both representations of the slow law, checks compressed rates against the direct formula, and tests selected finite rates with matrix exponential actions. Values below are floating-point evaluations of the inequalities, without interval certification. In the table $L$ bounds vertex TV by $L/r$ and $L_E$ bounds absolute daughter energy error by $L_E/r$ using the Gram matrix. Entries for the prefactors are rounded up.

| $n$ | scattering | $M$ | $h$ | $c$ | $\eta$ | $L$ | $L_E$ |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| 16 | off | 248 | .102333 | .243308 | .937700 | .02764 | .08986 |
| 16 | on | 4119 | .006853 | .006901 | .787412 | .29624 | 1.44950 |
| 64 | off | 998 | .102333 | .244432 | .939767 | .02163 | .07545 |
| 64 | on | 16582 | .006853 | .006900 | .784134 | .26487 | 1.28611 |
| 400 | off | 6224 | .102333 | .244520 | .942426 | .02187 | .07636 |
| 400 | on | 103482 | .006853 | .006900 | .784608 | .26610 | 1.29245 |

At $n=16$, $t=31/8$, scattering changes mean daughter energy by $+0.013298$ for aligned labels and $-0.009575$ under full mixing. Since daughter energy lies in $[0,20]$, the two-run error relative to aligned labels is at most $40rt$. Relative to the fully mixed limit it is at most $(L_{E,\rm on}+L_{E,\rm off})/r$. The numerical bounds therefore preserve the positive sign for $r\le0.000085$ and the negative sign for $r\ge161$. These are sufficient regimes. They do not locate a unique crossing. At $r=8$ with scattering the observed vertex TV error is $0.001117$ versus the bound $0.03703$.

At the same $n$ the long-time aligned plateau, slow law at $\tau=1$, and final equilibrium give daughter energies $6.221285,6.344767,6.441951$ with scattering and $5.506989,5.527331,5.539604$ without. Taking $r\to0$ before $t\to\infty$ selects the plateau. Reversing these limits gives equilibrium. The assumed label refresh has no independently calibrated physical rate.
