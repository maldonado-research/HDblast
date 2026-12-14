# How far do the bouncing shells expand?

The two $R=-0.300$ histories turn upward once, expand by **less than 0.213% in radius**, then recollapse. The two $R=+0.300$ histories contract throughout. The weaker controls $R=\pm0.125$ also contract throughout for both inputs. Here “throughout” extends from contact through any regular continuation of the same reduced equations with nonnegative energy and no renewed incident drive. The continuation argument below puts a finite upper bound on the duration of such a solution.

## Bounds through recollapse

The input names abbreviate 0-16384 and 1-16384. All event times are proper model time $t$ **from contact**, including the incident pulse. The following enclosures use the finer subdivision for $R=-0.300$.

| Input | Upward zero of $H$ | Downward zero of $H$ | Peak positive $aH$ | Logarithmic growth |
|---|---|---|---|---|
| 0 | 6.83463–6.96204 | 8.79903–9.04838 | 0.00061869–0.00088040 | 0.00016620–0.00028495 |
| 1 | 6.23985–6.29418 | 10.57060–10.80740 | 0.00285782–0.00316788 | 0.00178966–0.00211985 |

The speed is $\max_t(aH)_+$, with $x_+=\max(x,0)$. Growth is $N_+=\int H_+\,dt$. The single positive interval makes $N_+=\ln(a_{\rm down}/a_{\rm up})$. The upper limits on $\exp(N_+)-1$ are 0.0286% and 0.213%. For the six contracting cases both positive observables vanish. The coarser subdivision agrees on every classification and gives $aH<0.0034$ and $N_+<0.0024$ for all eight histories. These are deterministic bounds on the specified initial value problems. They convey no probability of occurrence in nature.

In [the results](turns.csv), each pair of min and max columns encloses one quantity. The checkpoint is the solver's chosen time **by which the contraction test holds**. It can differ between subdivisions. It does not locate the first instant at which a mass threshold is crossed. Unpaired values are independent point estimates for the two bouncing cases. Zeros in the event and bounce columns for contracting cases mean inapplicable.

## Model and exact input convention

Use the [archived shell law](../HDBLAST_FINITE_CHANNEL_20261213/line.py), its [joined channels](../HDBLAST_ECHO_GEOMETRY_20261213/junction.md) and the [input reader](../HDBLAST_ANGULAR_RESOLUTION_20261214/background.py). The Python reader checks the hashes of the original implementation and the JSON inside [the source archive](../HDBLAST_PAIR_SOURCE_20261213/previous/inputs.zip). Regard the decoded binary64 contact radius $a_0$, initial $H$ and incident knots as exact numbers. Start with $\phi=u=r=0$. Interpolate $j$ linearly in proper time through the last knot, then set $j=0$ immediately. Both last samples are nonzero. Set the initial mass from the constraint exactly. The archived mass would give an initial constraint residual of about $2.2\times10^{-18}$ using exact arithmetic on the decoded values.

Set $H=\dot a/a$, $L=a^{-2}$, $u=\dot\phi$, $z=u^2/2+r$ and $e=V+z$. Use $m=0.08$ and the same piecewise potential $V$ and port $b$ as in the archived law. In particular $V=P x^2(3-2x)$ for $x=\phi/D\le1$, with $P=0.01272$, $D=0.0012$. Above $D$ the smooth join of width $0.00003$ leads to a quadratic. Both the join and the quadratic are squares divided by two. Thus $V\ge0$ on every branch. Write $F=j^2$, $B=(j-bu)^2$. The shell gravity and energy balances are

$$
H^2+L=e(2+e)+ML^2,\qquad
\dot H=L-2ML^2-(1+e)(3u^2+4r)-F-B,
$$

$$
\dot M=-2a^4[(1+e+H)F-(1+e-H)B],\qquad
\dot e=F-B-H(3u^2+4r).
$$

With $\alpha=a/a_0$, $ds=dt/\alpha$ and $v=\alpha u$, take unit impedance, round trip 2 in $s$, no prehistory, and a semi-infinite transmitted line with no incoming disturbance. At the junction the power fraction returned is $R^2$. The outgoing velocity $A$ and force $h$ satisfy

$$
A(s)=v(s)-RA(s-2),\qquad
h=\alpha^{-4}\left[v(s)+2\sum_{k=1}^{\lfloor s/2\rfloor}(-R)^k v(s-2k)\right].
$$

The remaining equations are $\dot u=2bj-(3H+b^2)u-V'-h$ and $\dot r=hu-4Hr$. For $G(s)=\int_0^s A(q)^2\,dq$ extended by zero for negative arguments,

$$
\alpha^4r=G(s)-R^2G(s-2)
=[G(s)-G(s-2)]+(1-R^2)G(s-2)\ge0.
$$

Indeed the derivative with respect to $s$ is $A(s)^2-R^2A(s-2)^2=\alpha^4hv$. This accounts for energy in both segments including the transmitted part. No assumption of thermal equilibrium enters.

The interval solver substitutes $ML^2=H^2+L-e(2+e)$ directly, giving

$$
\dot L=-2LH,\qquad
\dot H=-L-2H^2+4V+2V^2-2z^2-(1+V+z)u^2-F-B.
$$

Differentiating the reconstructed mass recovers its balance law without dividing by $H$, so this substitution is valid at either turn.

## Why a later regular bounce is excluded under these laws

The interval test checks $M>m_0=9.4$ at the end of the input. From then through the checkpoint $H<0.7$ and $e\ge0$, hence $\dot M=2a^4(1+e-H)B\ge0$ even during the brief expansion. At the checkpoint $a=a_c$, $H<0$ and $m_0/a_c^2>1.001$. On any subsequent contracting interval with the same laws, $e\ge0$ and no new input, $M$ remains nondecreasing. Thus

$$
H^2\ge(m_0-a^2)/a^4>0,\qquad
\dot a\le-\sqrt{m_0-a^2}/a.
$$

These bounds persist up to any proposed first regular zero and preclude it. They also imply $d\sqrt{m_0-a^2}/dt\ge1$. The remaining proper time of a regular positive-radius continuation is bounded by

$$
\Delta t\le\sqrt{m_0}-\sqrt{m_0-a_c^2}
<\sqrt{9.4}\,(1-1/\sqrt{1001})<2.970.
$$

If $a$ tends to zero, the intrinsic closed FLRW Kretschmann scalar obeys $K\ge12(H^2+L)^2\ge12m_0^2/a^8$ and diverges. The hypotheses could fail earlier. This is a conditional lifetime ceiling in model units. It gives no guarantee of reaching zero radius and no conclusion about a global bulk singularity. A new pressure sector, incoming flux, or modified gravity would require a fresh test.

## How the bounds were checked

[The C++17 calculation](afterturn.cpp) extends the [earlier interval method](../HDBLAST_FINITE_CHANNEL_20261213/enclosures.md). It assumes IEEE binary64, nearest rounding, gradual underflow and ordinary correctly rounded basic arithmetic. Each interval arithmetic operation expands endpoints with nextafter. Compiler options disable contraction and fast math. Square roots and the inverse tenth root in $b$ are proposed numerically and checked by interval powers. Constants in the laws and each signed reflection amplitude are enclosed as rationals.

1. Use one or two equal proper-time substeps per input segment. After cutoff, step in $s$ with nominal length $2^{-12}$ divided by the refinement factor. Replace $2^{-12}$ by $2^{-20}$ near the initial pulse and its returns as specified in the source. Convert each such step to a proper-time interval using $dt=\alpha\,ds$. Restrict $s<26$ so at most 12 delayed terms occur. For each term, enclose $v$ over all past step intervals intersecting the lagged clock interval, including zero for any prehistory. Ordered lower clock endpoints and lag lookup are checked. This procedure needs no interpolation between histories.

2. Enclose the whole trajectory on a step by a first-exit argument. Use $0.44<\alpha<1.01$, $|H|<0.7$, $|u|<0.2$, $0\le e<0.12$, $-10^{-6}<\phi<1$ and $|V'|<17$. Then $L<0.235$, $|j|<5$ by the knots, $|b|<151$ by the law. The delayed sum including its factor 2 has magnitude at most $2(0.3/0.7)(1.01)(0.2)$, so $|h|<10.1$. Substitution gives absolute proper derivative bounds $(0.4,1300,0.2,6400,8)$ for $(L,H,\phi,u,r)$. Starting from these bounds times the full elapsed-time interval and the initial state box, intersect three times with the integral enclosure obtained by evaluating the equations on the current box. The final tube must lie strictly inside the trial limits and satisfy the derivative bounds. Positivity of $r$ follows separately from the channel identity. Continuity excludes any first exit, and local existence follows stepwise because the force is locally Lipschitz in the current state, with known past terms and piecewise continuous drive.

3. Advance interval endpoints using integrated rates. The average of $j^2$ is $(j_0^2+j_0j_1+j_1^2)/3$ and the mean $\bar j=(j_0+j_1)/2$. The mixed term $2jbu$ uses $2\bar j$ times the range of $bu$ plus the range of $2(j-\bar j)(bu-c)$, where $c$ is any fixed midpoint of the $bu$ box. This retains the possible correlation. For $\phi$ use the integral remainder with $\dot u$. For $u$ write the rate as
   $f=2bj-(3H+\alpha^{-3}+b^2)u-V'$ plus the delayed force with its sign. Average $f$ at the initial state exactly in $j$. Enclose the correction by the step length squared divided by two times the range of $\nabla_{\rm state} f\cdot\dot{\rm state}$ throughout the tube, allowing any $j$ in that substep. This follows by freezing the incident value at each integration time and integrating the change in state up to that time. Piecewise bounds on $V''$ suffice since $V'$ is continuous and locally Lipschitz. Integrate the delayed part by its full interval range. This correction requires no differentiated echo. Intersect improved endpoints with the corresponding basic rate enclosures where implemented.

4. Enclose $H/\sqrt L$ on each whole step, retaining maxima with zero. Sum proper step lengths times interval ranges of $H_+$. A tube containing zero in $H$ must have a strict sign of $\dot H$. In each recollapse run the upward candidate times all precede the downward candidate times. Negative endpoint values of $H$ at contact and checkpoint, together with a positive lower bound on peak speed, require both crossings. Transversality and ordering exclude extra crossings. In the other runs every tube excludes zero. Decimal bounds round outward to $10^{-5}$ for times and $10^{-8}$ for speed and growth.

## Independent trajectory check

[The Python driver](afterturn.py) exposes a run function that builds the solver in a temporary directory, checks every row, and returns records for the CSV. Run with Python 3.10 or later, assertions enabled, NumPy, SciPy and g++ on the path. From this directory the following command prints all records.

    python3 -B -c "import afterturn; print(afterturn.run())"

For each $R=-0.300$ case, a separate integration uses the archived mass, RK4 on the pulse and DOP853 with integrated mass and energy after cutoff. It advances outgoing waves with cubic Hermite interpolation, integrates their squared polynomials and checks $G$ and $\alpha^4r$ at sampled nodes to absolute error below $10^{-8}$. The sampled constraint and energy defects are below $2\times10^{-10}$. It estimates the speed peak by sampling and local maximization. Both refinements put each event time, peak and growth estimate within the corresponding enclosure. All seven point estimates change by less than $10^{-5}$ in absolute units. For input 0, the fine numerical upward turn has $a\simeq4.564736$, $M\simeq9.429262$ and $e\simeq0.01305193$. These point estimates may initialize exploratory controls. Only the interval columns carry enclosure claims.

The two inputs and four fixed reflection amplitudes do not cover perturbations of the incident wave, a continuous range of amplitudes, additional sources or changes to the channel equations. A short turn demonstrates a possible reversal in a reduced model. Its small expansion and subsequent contraction prevent identifying that episode alone with a sustained hot expanding universe.
