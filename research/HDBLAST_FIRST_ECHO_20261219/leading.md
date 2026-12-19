# When does the source first distinguish two receiver gases?

The gravitational signal arriving at the emitter first distinguishes a finite-rate gas from a perfect fluid one derivative after the common leading signal. Distinguishing **two finite rates** costs one further derivative. The first changes in the source's own local power occur respectively at orders six and seven in time elapsed since return. They arrive later in the Taylor expansion than the changes of the source shear.

This is a matched calculation in the linear scalar quadrupole, with the same source history, spherical background and identical preparations on both copies of the receiving wall. The comparison between rates uses the specified single-rate damping of the stress quadrupole. Throughout we assume smooth one-sided expansions at the first intersections, regular characteristic charts, no impulses, and no unrelated disturbance arriving at the same time. Only the first response is at issue. We use the [metric evolution](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md), with an independent [curvature calculation](transmission.md) for the common leading term.

## Data leaving the receiver

Use $u$ for the background emitter clock labeling the outgoing null hypersurfaces. The wall first receives radiation at $u=0$, when its proper time since first light is $\tau=0$ and its radius is $r_1$. Write $N_1=1/\chi$ for its initial lapse, so $\tau=N_1u+O(u^2)$. Use $G=h_x$ in the gap, where $h$ is the full Hessian coefficient in the fractional angular metric and $x$ the affine length. Let $\Delta$ denote the first model minus the second. The returning datum in each case takes the form
$$
 \Delta G_{\rm wall}=\frac{a_n}{N_1r_1^2}\tau^n+O(\tau^{n+1}).
$$

| Comparison | $n$ | $a_n$ |
| --- | ---: | ---: |
| Physical wall versus smooth continuation across the first returning ray | 2 | $-\mathcal A/4$ |
| Gas with any fixed finite rate versus perfect radiation fluid | 3 | $2s_1/15$ |
| Gas with rate $\Gamma_a$ versus gas with rate $\Gamma_b$ | 4 | $-(\Gamma_a-\Gamma_b)s_1/30$ |

Here $s_1=2\Sigma_0(e/r_1)^3\chi^2 F_1(0)$ is the initial deposition contrast per unit proper time, and $\mathcal A$ is the [common wall tidal slope](../HDBLAST_RECEIVER_TIDES_20261219/reflection.md). The first row uses a local continuation of the fields on the side unaffected by the receiver. It is a way of reading a derivative jump in one solution. The subsequent rows compare physical boundary laws.

**First row.** Write $w=-R^2(G_x+2pG)$ for the coefficient of the trace-free null curvature with the affine generator $k=\partial_x$, where $p=R_x/R$. At the wall the normalized tide with $U+n$ (unit timelike cut normal plus outward wall normal) is $N^2 w$, using the wall lapse $N$. Relative to the smooth continuation, $\Delta w=\mathcal A\tau/N_1^2+O(\tau^2)$. At the tip $G$ agrees by common connection and $G_x$ agrees by common curvature. Its incoming derivative agrees by the characteristic equation, whose other data come from radial integrations from the emitter. Thus $\Delta G=O(\tau^2)$. With $\mathcal D=\partial_u-H\partial_x/2$, the wall derivative is $d/du=\mathcal D+(N^2/2)\partial_x$. The difference in $\mathcal D G$ is of order two or higher by the same radial equations. Consequently $d(\Delta G_{\rm wall})/d\tau=-\mathcal A\tau/(2N_1r_1^2)+O(\tau^2)$.

**Gas comparisons.** Use the [gas junction and moment equations](../HDBLAST_RECEIVER_TIDES_20261219/gaswall.md). The coefficient of the angular trace-free stress is $\Pi/3$ with both angular indices down. At the moving wall,
$$
 G_{\rm wall}=\frac{2}{N^2}
 \left[V+\frac{D_{\rm wall}-w_{\rm shift}+N\Pi}{r^2}\right],\qquad
 \partial_\tau\Pi=-(2J_{\rm wall}+\Gamma)\Pi
                    -\tfrac25(M_{\rm wall}+4\mathscr R S_{\rm wall}).
$$
Here $D_{\rm wall}$ is the affine displacement, $w_{\rm shift}$ the angular metric shift, $V=h_u-HG/2$, $M_{\rm wall}$ three times the radiation momentum density potential, $S_{\rm wall}=Nr^2G-\Pi$ the shear, $\mathscr R$ the background radiation density and $J_{\rm wall}$ the background expansion per direction. All other wall data in the first equation acquire differences one or more orders higher than $\Delta\Pi$. Indeed, the changed radial interval has width $O(\tau)$. Differences in $V$ and the radial metric integrals are bounded by a constant times $\tau\sup|\Delta G|$, and the displacement and momentum equations gain a time integration. The same estimate used in the gas comparison applies with $\Pi$ replaced by its difference.

For a single gas $M_{\rm wall}=-s_1\tau^2/2+O(\tau^3)$ and $\Pi=s_1\tau^3/15+O(\tau^4)$, giving row two. For two gases $\Delta\Pi=O(\tau^4)$, so $\Delta G,\Delta S_{\rm wall}=O(\tau^4)$ and $\Delta M_{\rm wall}=O(\tau^5)$. The only cubic forcing in the quadrupole difference is $-(\Gamma_a-\Gamma_b)s_1\tau^3/15$. It follows that
$$
 \Delta\Pi=-(\Gamma_a-\Gamma_b)s_1\tau^4/60+O(\tau^5),
$$
which gives row three. The estimates are for fixed finite rates. A formally infinite rate cannot be inserted in this Taylor series.

## Transport through the gap

Label a returning ray by the value $v$ of $u$ at the receiver when the ray leaves it. Its background trajectory and separation factor satisfy
$$
 x_u|_v=-H/2,\qquad \mathcal J=x_v,\qquad
 \mathcal D\log\mathcal J=-H_x/2 .
$$
The wall and source endpoint identities are $x(v,v)=X_{\rm wall}(v)$ and $x(u_{\rm arr}(v),v)=0$, where $u_{\rm arr}(v)$ is the arrival label on the emitter. At first reception $\mathcal J_0=N_1^2/2$. At first return let $u_*=u_{\rm arr}(0)$ and $\mathcal J_*=\mathcal J(u_*,0)$. Since $H=1$ at the emitter, $u_{\rm arr}'(0)=2\mathcal J_*$. Thus the wall time of launch of a ray reaching the emitter at $t=u-u_*$ satisfies
$$
 \tau(v)=\beta t+O(t^2),\qquad
 \beta=\frac{N_1}{2\mathcal J_*}=\chi\,\frac{\mathcal J_0}{\mathcal J_*}.
$$
The background mapping suffices for first variations of the shear and trace-free curvature since their background values vanish.

From the [radial metric equations](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md), using $s=R_u/R$,
$$
 \mathcal D G=
 \left(\frac{H_x}{2}-\frac32\mathcal D\log R\right)G
 -\frac32 p V+\frac{(w_{\rm shift})_x+p w_{\rm shift}+\psi}{2R^2},
 \qquad \mathcal D\log R=s-Hp/2 .
$$
Only the term proportional to $G$ contributes at the leading order of the difference. Before the first return the altered part of any outgoing ray out to the characteristic labeled $v$ has width $O(v)$. Radial integrations of $\Delta G$ provide $\Delta\psi,\Delta V,\Delta w_{\rm shift},\Delta(w_{\rm shift})_x$ with an extra power of $v$. This remains true for the shift derivative, since it is reconstructed using the integrated variable $I=pw_{\rm shift}-(w_{\rm shift})_x/2$. Integrating the characteristic equation with bounded coefficients, or applying Gronwall's inequality on the finite ray, therefore propagates an $O(v^n)$ difference with an $O(v^{n+1})$ integrated remainder.

For the last segment after $u_*$ the time span to arrival is only $O(v)$. The changed core profile $G_-$ has zero initial difference. Its right hand side is a bounded linear function of both profiles and the emitter data at fixed harmonic degree, so integrating on this segment gives $\Delta G_-=O(v^{n+1})$. More explicitly the joint sup norm of the profiles in these small characteristic triangles and of the surface state in equation (2) of [the emitter evolution](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) is bounded by $C v^n$ plus $C v$ times that norm. This bound closes for small $v$. The core profile and integrated surface state then gain one power. The final segment cannot replace the leading incident term.

The multiplicative transfer of $\Delta G$ to the emitter is consequently
$$
 \frac{\mathcal J_0}{\mathcal J_*}\left(\frac{r_1}{e}\right)^{3/2}.
$$
At the emitter $e^2G_\pm=Z\pm K$, with $K$ the inner spatial trace-free extrinsic curvature and $Z$ the material shear. The two leading amplitudes are equal. Using $T_i=t^i/i!$ gives
$$
 \boxed{\Delta K=B_nT_n+O(t^{n+1}),\quad
        \Delta Z=B_nT_n+O(t^{n+1}),\qquad
 B_n=\frac{n!}{2}\sqrt{\frac e{r_1}}\,\beta^{n+1}a_n .}
$$
The factor $\beta^{n+1}$ includes one power from affine transport in addition to the $n$ powers from the clock change.

## Which quantity responds first?

The core radial equation gives a further check. At the core boundary $p_-=-c$ with $c=\sqrt{1+e^2}/e$, and $V_-=G_+/2$ there by the two optical conditions. In the small core triangle the leading source for $\mathcal D\Delta G_-$ is $3c\Delta G_+/4$ from $-3p_-V_-/2$. Thus $\Delta(Z-K)=3cB_nT_{n+1}/2+O(t^{n+2})$. In particular a displacement inferred from shear alone can be misleading.

Set $\lambda=\ell(\ell+2)/e^2$, $D=\lambda-3/e^2$, $C_n=2\lambda D B_n/3$. We use $X=\kappa/D$, the [invariant spatial trace variable](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md), as a measure of bending. With a perturbed core it need not be a proper normal graph displacement. Integrating the emitter equations in increasing order gives
$$
 \begin{aligned}
 \Delta b_K&=-2D B_n T_{n+1}/3+O(t^{n+2}),&
 \Delta\psi_0&=\lambda B_n T_{n+1}/3+O(t^{n+2}),\\
 \Delta h_0&=B_n T_{n+1}/e^2+O(t^{n+2}),&
 \Delta X&=(C_n/D) T_{n+2}+O(t^{n+3}),\\
 \Delta\theta&=-C_n T_{n+2}+O(t^{n+3}),&
 \Delta\nu&=C_n T_{n+3}+O(t^{n+4}),\\
 \Delta q&=2C_n T_{n+3}+O(t^{n+4}),&
 \Delta F_1&=\tfrac14 C_n\Big(\sum_i h_i u_i\Big)T_{n+4}+O(t^{n+5}).
 \end{aligned}
$$
The constants are $A=\sqrt{1+e^2}$, $c=A/e$, $a=e/A$ and $g_*=3c-a$. Here $h_i,u_i$ are marker gains and rates. For example $\dot b_K$ starts with $-2D K/3$ and $\dot\psi_0$ with $\lambda Z/3$ in the differences. They feed $\dot\kappa$ and $\dot\theta$ through $-\lambda b_K$ and $-2D\psi_0$, respectively. The marker number and density respond through $-\theta$ and $-2\theta$. Another integration gives the marker fractions. The intrinsic scalar curvature of the comoving spatial cut responds as $4D\Delta\psi_0$. This is one integral of the shear. It precedes the change of $X$.

As a check on the opposite tide, the [core calculation](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md) gives $\Delta E=-C_nT_{n+1}+O(t^{n+2})$ and
$$
 \lambda\Delta(M+P)
 =c\Delta E/2+\tfrac12\mathcal V(0)\int_0^t\Delta E(s)\,ds+O(t^{n+3}),
 \qquad \mathcal V(0)=\lambda+3/(4e^2)-1/4 .
$$
The factor one half arises from the free core signal evaluated along the opposite ray, with argument $2s-t$ and zero extension before the new front. The potential correction to that signal is two orders higher on the shrinking triangle. Substitution in the [two null projections](transmission.md) gives, with $w$ contracted along $U+n$ and $z$ along $U-n$,
$$
 \Delta w_g,\Delta w_c=-4B_n T_{n-1}+O(t^n),\quad
 \Delta z_c=-3c^2B_n T_{n+1}/4+O(t^{n+2}),\quad
 \Delta z_g=-6\Sigma_* B_n T_n+O(t^{n+1}).
$$
The last equation uses the spatial and shear jump $\Sigma(18K-24Z)$. For $n=2$ the returning slope $\mathcal I=-4B_2$ agrees with the independently transported incident derivative.

## Local power at equal material age

The emitter lapse perturbation is $-qY/2$. The clock correction $\dot T_{\rm age}=-q/2$ gives $\Delta T_{\rm age}=-C_n T_{n+4}+O(t^{n+5})$. Because $\dot\Sigma=-j\Sigma$ with $j=g_*-8\Sigma$, the fractional density perturbation at equal proper time is $q+jT_{\rm age}$. The local emitted power per unit physical area is $J=\Sigma(g_*-8\Sigma+F)$. Therefore
$$
 \boxed{\Delta J_{\rm age}
 =\Sigma[(j-8\Sigma)\Delta(q+jT_{\rm age})+\Delta F_1]
 =2\Sigma_*(j_*-8\Sigma_*)C_n T_{n+3}+O(t^{n+4}).}
$$
Stars refer to the spherical history at first return. This power is distinct from the null dust coefficient in the affine chart and from energy per initial material element. The latter rate per initial area includes the change of physical area $-\Delta\nu$ times the background power. The harmonic has zero angular mean, so there is no net first-order change in the total luminosity.

There is a cancellation if $\Sigma_*=g_*/16$. The density derivative of the power then vanishes at return. The coefficient of $T_{n+4}$ in the local power difference becomes
$$
 \Sigma_* C_n\left[32(n+4)\Sigma_*j_*+\tfrac14\sum_i h_i u_i\right]
$$
by differentiating $j-8\Sigma$. The benchmark has $j_*-8\Sigma_*\simeq0.913205$.

## A relation between rate and stress comparisons

For matched sources and nonzero initial drive,
$$
 \frac{B_4}{B_3}=-\beta(\Gamma_a-\Gamma_b).
$$
The same relation holds between the leading **derivatives** of $X$ or of ordinary nondegenerate local power, since the response factors in the factorial basis are independent of $n$. For instance, the rate-pair seventh derivative of local power divided by the gas-versus-fluid sixth derivative is $-\beta(\Gamma_a-\Gamma_b)$. Ordinary Taylor coefficients include a further factorial ratio. This compares controlled model calculations. It does not infer a damping rate from a single observed history.

For $e=1.8$, $\ell=2$, $F_1(0)=1$ the [previous normalization](../HDBLAST_RECEIVER_TIDES_20261219/reflection.md) gives $\beta\simeq1.03479829$. The following are ordinary Taylor coefficients multiplying the indicated powers of $t$. For the last row take $\Gamma_a-\Gamma_b=1$.

| $n$ | $\Delta Z/t^n$ | $\Delta X/t^{n+2}$ | $\Delta J_{\rm age}/t^{n+3}$ |
| ---: | ---: | ---: | ---: |
| 2 | 0.003235924 | 0.0004438853 | 0.00002571827 |
| 3 | 0.001048227 | 0.00008627379 | 0.000004165514 |
| 4 | −0.0002711758 | −0.00001487933 | −0.0000006157810 |

The [series checks](leading.py) use exact rational arithmetic for arbitrary subleading spatial-curvature coefficients, the surface system and the core condition through the needed orders. They include stationary-power examples and the numerical normalization check. Run `python3 -I -B leading.py`. These are local consistency tests, with no uniform high-degree claim or assertion of observability.

## Compare with the characteristic solver

Run `python3 -I -B rates.py` with NumPy from this directory in the full research tree. The [comparison program](rates.py) calls [the metric solver](echo.py) separately for the perfect fluid and the gases with rates 0 and 1, holding the source response rate at 1. It uses the direct difference tables from the solver. Subtracting the large reference history from the full solution at the end can erase the seventh-order signal. The program divides each signed difference by its predicted leading term and compares 25 and 35 nodes per coordinate at four positive times since first return.

At $t=0.005$ the 35-node ratios are

| Field | Perfect fluid versus smooth continuation | Free gas versus perfect fluid | Rate 1 versus rate 0 |
| --- | ---: | ---: | ---: |
| Material shear $Z$ | 1.00360 | 0.99607 | 0.99812 |
| Bending variable $X$ | 1.00072 | 0.99619 | 0.99764 |
| Local power at equal age | 1.00388 | 1.00050 | 1.00208 |

The largest ratio change across the two grids in this check is below $5\times10^{-6}$ in the tested arithmetic. The rate-pair power difference here is only about $-4.82\times10^{-23}$, obtained by subtracting two much smaller responses than the full histories. Grid agreement tests numerical consistency. It does not give a rigorous error bound or imply that such small signals could be measured.
