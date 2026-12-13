# Can one current suppress two growing waves?

The answer depends on which electric combination the charges can see. In a limiting test, let one current keep $y_3+b y_{12}=0$ perfectly from contact. Use positive magnetic seeds and put one thousandth of the original seed energy in harmonic 12. **Reversing the relative sign of one projection changes the energy test dramatically** even though the magnitudes of both couplings are unchanged.

| Ideal constraint | Bound on the two waves in shell density units |
|---|---|
| $b=+1/\sqrt{999}$ | Below $1.3\times10^{-16}$ throughout either tested history |
| Within .0001 of that positive ratio | Below $1.6\times10^{-6}$ throughout either tested history |
| $b=-1/\sqrt{999}$ | Would require more than .0128 or .0466 by $s=735996$, with less than .00034 available to the waves |

Here the two histories are the families of scalar speeds and incident signals in the [Cloud 9 energy test](https://github.com/maldonado-research/HDblast/blob/15057b9f08b93f04a4c12185c173e15dee092b9a/research/HDBLAST_ENERGY_RETURN_20261212/spectrum.md). The last row rules out the simultaneous assumptions. Such energies cannot actually be reached while keeping that energy supply and scalar motion. The upper bounds do not prove that the underlying scalar trajectory is realized.

More generally, **the ideal constraint fails the budget for every $b$ in $[-.4,.02]\cup[.045,.4]$**. There is no claim that the whole gap between intervals is viable. A necessary condition for finite currents is given below.

## When the test applies

With two equally weighted patches sensing $y_3\pm\zeta y_{12}$ the sensing matrix has determinant $-2\zeta$. Both electric amplitudes must vanish if both projections vanish and $\zeta\ne0$. Two independent local responses of the same charged species can span both directions. The present test instead uses a single projected combination. It also applies to a collection of proportional rows. A small field in one patch at one instant does not establish this reduction.

The constraint is an ideal control limit. A real population starting empty need not supply the required current. In this limit the current does no work, since it is parallel to $(1,b)$ and the electric field is perpendicular. The two different curl eigenvalues still mix directions during the motion. The sign of $b$ is physical here only relative to the fixed signs of the two seeds. A change of basis that flips both the second mode and its coupling changes no prediction.

## Inputs and energy available

Use $s=\lambda t$ from contact, $\alpha=a/a_0$ and $d\eta=ds/\alpha$. Here $t$ is proper shell time in units of $L$, $452540941<\lambda<452540942$, $5.201\times10^9<B<5.202\times10^9$ and $a_0$ is the contact radius. Require $4.69\le a\le4.71$, $-.02\le H\le0$ with $H=d\log a/dt$. Thus $.99996<\alpha\le1$ and $\eta<740000$ throughout the test. Use the 16,384-step pulse 0 or 1, linear incident interpolation $j(t)$, and the corresponding lower bounds on the scalar speed $u=d\phi/dt$. Explicitly take $0\le u\le3\times10^{-8}$ on $s\in[0,24]$, $1.5\times10^{-8}\le u\le1.1\times10^{-7}$ on $[24,48]$, then $u\ge u_j$ throughout each successive closed block ending at $s_j$. Pairs $(s_j,10^{12}u_j)$ are in the preceding study's lower0.json and lower1.json. These floors depend on the reference calculations. A solution free to slow down can leave them.

Assume the same mean shell energy law as in Cloud 9. Non-tension density $e$ starts below $10^{-50}$. All components have nonnegative energy and mean pressure no larger than their energy. Reflection removes nonnegative power, and there is no extra source. Then $\dot e\le j^2+.12e$. At each block endpoint, including the full incident segment containing the latest possible time, use
$$
 e(s_j)\le E_j=
 \frac{10^{-50}+\int_0^{t_{\rm next}}j(t)^2dt}
 {1-.12s_j/452540941},
$$
where $t_{\rm next}$ is the first knot at or beyond $s_j/452540941$. This also bounds the preceding block. The [checker](rank.py) integrates the squared linear functions exactly and obtains $E_j<.014$. Consequently $|u|\le\sqrt{2E_j}$ and $0\le\phi<.0012$ from $\phi(0)=0$. In this range $V(\phi)=.01272v^2(3-2v)$, $v=\phi/.0012$, increases. At the last endpoint subtract both the kinetic floor $u_j^2/2$ and the potential evaluated at the lower displacement $\sum u_i\Delta s_i/452540942$ from block 1 at $s=48$ onward. The residual upper bounds for the waves and any other sectors are below .000302 and .000337, respectively.

## Exact projected equation

Use the Cloud 8 comoving normalization with $\epsilon=2\times10^{-25}$. In the order $(3,12)$ put
$$
x(0)=(p,q)=(\sqrt{9.99\times10^{-36}},10^{-19}),\quad y(0)=0,\quad
G=\frac{\alpha Bu}{\lambda},\quad k=\frac3{a_0\lambda},\quad K={\rm diag}(k,4k).
$$
The shell density of the waves is $\epsilon(|x|^2+|y|^2)/(2\alpha^4)$. The model with one projected current $J$ obeys
$$
 x'=Ky,\qquad y'=(G\,{\rm Id}-K)x-(1,b)^T J ,
$$
where primes denote $\eta$ derivatives. Write $I=\int_0^\eta(y_3+b y_{12})\,d\eta$ and put $P=y_{12}-b y_3$, $Z=\int_0^\eta P\,d\eta$. Reconstruct the two magnetic components as
$$
 x_3=p+\frac{k(I-bZ)}{1+b^2},\qquad x_{12}=q+\frac{4k(bI+Z)}{1+b^2}.
$$
Direct projection cancels the current, giving the exact identity
$$
 P'=G(q-bp)-k(4q-bp)+RZ+CI,\quad
 R=k\frac{(4+b^2)G-(16+b^2)k}{1+b^2},\qquad
 C=3kb\frac{G-5k}{1+b^2}.
$$

### Why perfect alignment changes the result

The ideal constraint gives $I=0$. At $b=q/p$ the large term $G(q-bp)$ vanishes. A small curl forcing $-3kq$ remains. To check a neighborhood $|b-q/p|\le d$ on each time block, put $\bar G_j=B_{\max}\sqrt{2E_j}/\lambda_{\min}$ and let $k_-,k_+$ be the extreme bounds on $k$. Then
$$
 |P'|\le c+r|Z|,\quad
 c=\bar G_j p d+k_+(3q+p d),\qquad r=4k_+(\bar G_j+4k_+).
$$
Propagate upper bounds $z,v$ on $|Z|,|P|$ by $z'=v,\ v'=c+rz$, starting from zero, using $\Delta\eta\le \Delta s/.99996$ and including the initial 48 units in the first block. These nonnegative bounds increase throughout. For $h$ the upper step and $w=rh^2<1$, put $S_m(w)=\sum_{i\ge0}w^i/(2i+m)!$. The update is
$$
 (z,v)\mapsto(S_0 z+h S_1 v+c h^2 S_2,\ S_0 v+h S_1(rz+c)).
$$
For $m=0,1,2$ the tail after $i=8$ is less than $1/300$ of term eight, by the ratio bound $1/(17\cdot18)$. Use $|x|\le\sqrt{p^2+q^2}+4k_+z$ and $|y|=|P|/\sqrt{1+b^2}\le v$. The first two rows of the table follow with $d=0,.0001$.

### Lower bound away from alignment, including a finite-current test

Let $\sigma={\rm sign}(q-bp)$, $U=\sigma P$, $T=\sigma Z$. For nonzero $b$ in the stated intervals an actual finite-current solution preserving the scalar floors must at some time after the startup reach
$$
 {\rm sign}(\sigma b)\,I<-2\times10^{-11} .
$$
The restriction is on a signed impulse. The electric field may vanish at the endpoint. It can be tiny compared with the impulses on actual charged histories. The argument does not rule out a finite current that allows this impulse. For $b=0$ the uncoupled wave fails the budget irrespective of $I$.

To prove this, suppose the inequality is never met from $s=48$ onward. During startup assume initially empty matter and the usual passive work balance in contraction. In particular $W=(|x|^2+|y|^2)/2$ and charged energy $D\ge0$ obey $(W+D)'\le G x\cdot y\le G(W+D)$. Ideal clamping meets this with $D=0$. The upper bounds on $G$ through $s=48$ imply $|x|,|y|<3.17\times10^{-18}$ by integration, using $\exp z\le1/(1-z)$ for $0\le z<1$. The magnetic change is smaller than $10^{-24}$. For the tested intervals $\sigma(x_{12}-b x_3)$ is therefore positive throughout startup. Dropping its nonnegative contribution in $U'$ gives $U\ge-\delta$ at $s=48$, where $\delta=10^{-24}$. Also $T\ge-L$ there, $L=2\times10^{-16}$.

For a closed subinterval with $|b|\le m$ let $h_0$ bound $|q-bp|$ from below and $\ell$ bound $\max(0,\sigma(4q-bp))$ from above. For $s\ge48$, $G\ge G_{\min}=.99996B_{\min}(6\times10^{-8})/\lambda_{\max}>5k_+$. Use
$$
 c_0=k_-\frac{4+m^2}{1+m^2},\quad
 c_0(G-4k_+)\le R\le 4k_+G,\qquad
 h_* = h_0-\frac{k_+\ell}{G_{\min}}-3k_+m(2\times10^{-11})-4k_+ L .
$$
For the ideal opposing sign in the table, replace $2\times10^{-11}$ here by zero. While $T+L\ge0$ the exact projected equation implies
$$
 U'\ge G h_*+c_0(G-4k_+)(T+L).
$$
For a comparison without negative initial data put $Y=U+\delta$, $X=h_*+c_0(T+L)-c_0\delta(740000-\eta)$. Then $X'=c_0Y$, $Y'\ge(G-4k_+)X$ as long as the shifted coordinate used above is nonnegative. Since $T'=Y-\delta$, we must account for possible motion below $-L$. In fact the startup estimate $|T(48)|\le1.08(3.17\times10^{-18})48/.99996$ leaves more than $740000\delta$ of clearance to $L$. Thus $Y\ge0$ prevents a first exit. The comparison starts at $s=48$ with $Y\ge0$ and $X\ge h_*-740000c_0\delta>0$.

Propagate lower bounds on each speed block by the nonnegative matrix exponential through cubic order as in Cloud 9, replacing $G$ by $.99996 B_{\min} u_j/\lambda_{\max}$ and the block duration by $\Delta s\le\Delta\eta$. The final wave density must be at least $\epsilon(Y-\delta)^2/[2(1+m^2)]$ using the positive lower bound on $Y-\delta$. Across the stated coupling intervals the result exceeds .00038 in both pulses, contradicting the cap of .00034. In particular perfect clamping with $I=0$ cannot preserve these drives. The argument uses fixed $b$. A rotating response direction or two independent currents would change the projected equation.

Run the [rational checker](rank.py) after preparing the previous inputs.

    python -I -B rank.py

The checker subdivides each coupling range, rounds square roots outward and rounds each lower or upper propagation outward at spacing $10^{-42}$. This is an exploratory comparison of projected equations conditional on the stated inputs, with no inference about a natural alignment probability.
