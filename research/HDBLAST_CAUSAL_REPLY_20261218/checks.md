# Reproducing the signal and budget calculations

[Overview](README.md) · [Ordering proof](order.md) · [Energy limit](ceiling.md) · [Radial motion](motion.md) · [Tensor waves](tensor.md)

Use Python 3.12 or later, with assertions enabled. In the repository or cumulative archive keep the sibling studies HDBLAST_EMITTER_LAUNCH_20261218 and HDBLAST_STATIC_EMITTER_20261218 in the same parent folder. From the folder containing this file run

    sha256sum -c SHA256SUMS
    python3 -I -B bounds.py
    python3 -I -B motion.py
    python3 -I -B tensor.py

The first program checks the light paths and mass, yield and proper-energy bounds. The second checks the elementary inequalities for the moving layer. The third checks rational bounds and tests current identities at sample points. The proofs of the identities and comparisons are in the accompanying notes.

## Interval method

[The enclosure program](bounds.py) checks the SHA-256 values of the earlier routines it uses, including a transitive check on the interval class. The endpoints are integers in units of $10^{-26}$ with outward rounding, including square roots. Input decimals in the proof are exact fractions. For the launch calculation it encloses the gap and free-wall integrals on 48 panels with a degree-11 remainder on each. For each numerical seed for $z_1$ it checks the signs at the seed plus and minus $10^{-16}$. At the formal limit $e=2$, $z_1=1/2$ exactly.

Use $s=z_1-z$ after first reception. With $C=1/(xH)$ and $\Delta u=u-d(e)$ the state derivatives are

$$
 \frac{d}{ds}(\mu,Y,\Delta u,b)=
 C\left(-\mathcal P,\frac{\mathcal P}{2x},1,\frac{1+b^2-\mu b^4}{2}\right).
$$

The initial state is $(8,0,0,z_1)$. Use 64 steps, increased to 128 for the lifetime budgets. On each step of length $h$ enclose the trial state in the incoming interval plus componentwise radii $h(40,14,3,3)$. The code checks every derivative is strictly below the corresponding speed in magnitude throughout this box. A first exit is therefore impossible. The Taylor polynomial through degree 8 at the start plus the interval degree-9 coefficient over the box times $h^9$ encloses the outgoing state. The inward characteristic is continued formally where needed to evaluate a sign. No physical claim depends on a path through a fictitious continuation of the gap.

Each row brackets a unique root of $M=b(u_f)-1/e$. The left value gives strictly negative $M$ and the right strictly positive $M$. The [comparison proof](order.md) supplies uniqueness and bounds the other power histories.

| Receiver deadline | Power | Lower $e$ | Upper $e$ |
|---|---|---:|---:|
| 6 | maximum | 1.81750538160 | 1.81750538161 |
| 6 | vacuum | 1.83621023268 | 1.83621023269 |
| $\infty$ | maximum | 1.73908182773 | 1.73908182774 |
| $\infty$ | vacuum | 1.76526087168 | 1.76526087169 |

At $e=1.8$, first reception is at $a\simeq2.46674813$. Full power gives
$$
 .29484362154<\Delta u_6<.29484362158,\qquad
 1.85978464221<r_{\rm inward}(u_6)<1.85978464225.
$$
The inward ray has yet to reach 1.8. It arrives there at $.33560525<\Delta u_{\rm ret}<.33560527$. A reply at that label arrives at $7.47206705<a<7.47206707$. The saturated case assumes continued power through the response. Since the ordering holds for **each** terminal radius, this also proves minimality of the reply radius across histories.

As an extra check for the [moving example](motion.md), an artificial constant power of 16 from the same initial label still leaves the signal above 1.83099 at the corresponding deadline. This exceeds the allowed marker power and bounds its causal reach by mass comparison. The moving-layer proof also gives a direct bound without this comparison.

## Approaching the last reachable ray

For either extremal branch write $M(e,z)=b(u(e,z);e)-1/e$, evaluated when the receiver reaches inverse radius $z$. Let $e_c$ be its lifetime threshold. The first-light equation has a nonzero derivative in $z_1$. After shifting the clock to launch the extremal ODEs are smooth in $e,z$ near $(e_c,0)$, with $Hx>0$. The comparison proof shows the terminal $b$ at fixed $z$ increases with $e$, so $M_e\ge1/e^2$. At the crossing,

$$
 M_z=-\frac{1+b^2-\mu b^4}{2Hx}<0 .
$$

The implicit function theorem gives $z_{\rm reply}=-(M_e/M_z)(e-e_c)+O((e-e_c)^2)$. Thus as $e\downarrow e_c$ from above,

$$
 a_{\rm reply}=\frac{K}{e-e_c}+O(1),\qquad
 K=-\frac{M_z}{M_e}>0,\qquad
 t_{\rm reply}=-\frac{\log(e-e_c)}{\sqrt{17/64}}+O(1).
$$

Here $t$ is **receiver proper time** from the initial slice. The logarithm follows by integrating $dt=-dz/(zH)$ with $H=\sqrt{17/64}+O(z^2)$. This proves the exponent for both specified branches. A general family of schedules that varies with $e$ need not have the same crossing behavior.

## Independent numerical comparisons

With mpmath 1.3.0 installed in the selected Python environment, run

    python3 -I -B independent.py
    python3 -I -B pole.py

[Independent integration](independent.py) works in elapsed retarded time. It evolves $D$ using $D_u=D(A-D)(4D-2A+1/A)/e$ on the saturated branch, finds event times and compares with direct quadrature of the mass clock. At 55 decimal digits, Taylor orders 40 and 60 agree within $10^{-25}$ on the tested finite quantities at 1.8 and the limiting budgets. Switching the output off after $u_6$ changes the numerical reply radius at 1.8 to about 7.52083425.

[The scaling test](pole.py) uses $T=u_\infty-u_{\rm ret}$. The speed of the inward ray cancels, giving $K=1/[(Hx)_\infty T'(e_c)]$. Fourth-order symmetric differences at spacings $10^{-6}$ and $10^{-8}$, plus an analytic vacuum derivative, give the numerical estimates below.

| Branch | $T'(e_c)$ | $K$ |
|---|---:|---:|
| Full power | 2.98043209 | 0.39686213 |
| Vacuum | 3.13904533 | 0.37680903 |

The test also solves for actual reply radii at separations $10^{-3},10^{-6},10^{-9},10^{-12}$ and checks convergence of $(e-e_c)a_{\rm reply}$. These coefficient estimates, the switched-off control and high-precision comparisons are numerical evidence. The signed interval checks above certify the threshold brackets.
