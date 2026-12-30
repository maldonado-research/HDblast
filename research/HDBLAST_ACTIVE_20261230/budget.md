# Can a four-level wall pay for release and recoil?

[Study](README.md) · [Bounds](budget.csv) · [Check](budget.py) · [Release data](states.csv) · [Junction data](wall.csv)

**The auxiliary wall can cover both operations.** Even a control in the coupled ground state costs energy to release. A small final cost would still allow a much larger intermediate withdrawal. Two independent inequalities bound the full withdrawal during monotone release. The second also leaves enough for a separate spring experiment at either test period with coupling up to 0.04, without using the numerically evolved endpoint.

## Which energy is available?

Use the [radiation continuation and clock](../HDBLAST_PROBE_20261229/clock.md) at radius four. Keep the recorded mass and total wall density above tension, replace the remaining bulk waves by vacuum and assume total pressure $\rho/3$ above tension. In conformal units $c=256\rho_4$, $B=10^4 c$. During the switch,

$$
 B=|p|+E-G_0 g/g_0,\qquad
 E=\langle K+h(g)\rangle,\qquad K=T_Y+(Y^2-1)/2.
$$

Here $T_Y$ is nonnegative pump kinetic energy. The field energy $h$ sums oscillators of frequency $\omega_n=\sqrt{n^2+g^2Y^2}$, subtracting each instantaneous zero-point energy. The 30 real oscillators have multiplicities $n^2$ for $1\le n\le4$. The release coupling $g$ falls from $g_0=10$ to zero over 0.15 conformal time. $G_0$ is the initial joint ground energy and $E_i=G_0+H$. The positive clock momentum $p$ pays for the difference between the calibrated initial and final energies. Each control is checked on each of its two comparison walls. The initial reserve changes to keep $B$ fixed.

A uniform bound $E\le C<B$ guarantees $p\ge B-C>0$ by continuity, since $G_0 g/g_0\ge0$. The earlier estimate $E_i+150L$ with pump box half-width $L$ exceeds $B$ in every row. That inconclusive test motivates retaining the negative force from the field coordinates.

## A bound independent of radial basis size

Label oscillators by $i$, write $\omega_i$ for the corresponding frequency and set $r=g_0-g$. In exact continuous time the explicit change of the Hamiltonian gives

$$
 E_r=X/2-gQ,\qquad
 X=\sum_i\langle gY^2/\omega_i\rangle,\qquad
 Q=\sum_i\langle Y^2 q_i^2\rangle.
$$

Flat parts of the schedule conserve $E$. Let $P=\sum_i\langle(gY/\omega_i)^2 p_i^2\rangle$ with $p_i$ the oscillator momenta. Apply Cauchy–Schwarz to the two lists of vectors $(gY/\omega_i)p_i\psi$ and $Yq_i\psi$. The canonical commutator fixes the magnitude of the imaginary part of their inner product to $X/2$. Thus $4PQ\ge X^2$. Also,

$$
 P+g^2Q-gX=2\sum_i\langle(gY/\omega_i)^2 h_i\rangle
 \le 2\langle h\rangle\le 2E+1=A.
$$

Each $h_i=(p_i^2+\omega_i^2q_i^2-\omega_i)/2$ is nonnegative at fixed $Y$. These are quadratic forms in the full oscillator space evaluated on the state. They remain valid for orthogonal compression of the Hamiltonian to the fixed radial basis. Applying a commutator to individually truncated coordinates and momenta would be invalid.

Combining the two inequalities gives $g^2Q^2-(A+gX)Q+X^2/4\le0$. Its smaller root bounds the work rate from above. With $X\le30 L$,

$$
 E_r\le \frac{X}{1+\sqrt{1+2gX/A}}
 \le \frac{30L}{1+\sqrt{1+60gL/A}} .
$$

The continuous limit covers $g=0$. Since $g_r=-1$, direct differentiation shows that $\sqrt A+\sqrt{A+60gL}$ cannot increase. Its value is always at least $2\sqrt A$. Hence at every time

$$
 E\le\frac{(\sqrt{A_i}+\sqrt{A_i+600L})^2}{8}-\frac12,\qquad A_i=2E_i+1 .
$$

This is **weighted_cap**. It needs neither a speed estimate on the sine grid nor a particular distribution of radial excitations. It still uses the pump box and four oscillator levels.

## A tighter bound for the actual matrices

At the retained radial sizes, $\sum_i q_i^2$ after compression is bounded below by a strictly positive $\lambda$. To see this, take one multiplet with reference frequency $f_n$ from [the launch](launch.py). Multiplying its squared-radius matrix by $f_n$ gives a tridiagonal matrix with diagonal $2k+n^2/2$ and squared off-diagonal $k(k-1+n^2/2)$ between $k-1$ and $k$. Subtract a scalar from each diagonal and test successive elimination pivots for positivity. The verifier uses exact fractions and an upper bound on $f_n$ to certify a lower bound for each radius squared in steps of 0.0001. Their sum **radius_min** is at least 0.3762. This positive floor depends on truncation.

On any interval $a\le g\le b$,

$$
 E_r\le \max_{0\le y\le L}\left(c_b y-a\lambda y^2\right),\qquad
 c_b=\frac12\sum_{n=1}^4\frac{n^2 bL}{\sqrt{n^2+b^2 L^2}}.
$$

Indeed $g|Y|/\omega_n$ increases in $g|Y|$, and $Q\ge\lambda\langle Y^2\rangle$. Evaluate at the vertex clipped to $L$, or at $L$ if $a=0$. Every upper bound is nonnegative, so summing over all 512 equal intervals bounds the work to any intermediate point too. Adding $E_i$ gives **radial_cap**. Subtracting this cap from $B$ gives **switch_floor**.

## A conditional check without the pump box

Consider a canonical pump with the same initial $E_i$ and pump energy $K_i$, still with four field levels. Assume regular evolution with finite moments. No transfer of those initial energies from the finite simulations has been established. The following check tests what those energies would allow.

Write $s=\sqrt{\langle Y^2\rangle}$ and $v=\sqrt{1+2E}$. Initially $s\le\sqrt{1+2K_i}$. Since the field terms commute with $Y$, the canonical velocity relation gives $|ds/d\eta|\le\sqrt{\langle P_Y^2\rangle}\le v$. The weighted proof above needs only $X\le30L$, so a bound on $s$ suffices in place of a box.

On a time cell of width $h$, let $a,b$ be the initial and final couplings. Take upper bounds $s_0,v_0$ on the starting moments and put $V=\max(v_0,\sup v)$ on that cell. Then $L=s_0+hV$ bounds $s$. The decreasing combination above implies

$$
 V\le \frac C2-\frac{30 bL}{C},\qquad
 C=v_0+\sqrt{v_0^2+60aL}.
$$

Equivalently $V-v_0\le\alpha(\sqrt{v_0^2+60aL}-v_0)/2$, where $\alpha=1-b/a$. This expression increases with $a$ and decreases with $b$ at fixed $L$, so rounding $a$ up and $b$ down is safe. Squaring and substituting $L$ gives an explicit upper bound

$$
 V\le v_0-z+\sqrt{z^2+c_*(s_0+h v_0)},\qquad
 c_*=15a\alpha^2,\qquad z=(\alpha v_0-c_* h)/2 .
$$

Use this upper bound and $s_0+hV$ as the next starting values. The verifier uses 64 equal cells of the cosine-squared schedule, enclosing the couplings by repeated half-angle identities. Since each step bounds the entire cell and never decreases the upper bound on $v$, the last step gives a peak **canonical_cap**. This argument uses canonical pump velocity only in the separate unboxed model.

## The subsequent spring

Use the [reciprocal spring](../HDBLAST_FOURTH_LEVEL_20261229/filter.md) with $U=40$ and coupling $g_s$ distinct from $g$. Start it at rest at zero. Let $p_0$ lower-bound the clock reserve after release and $F$ upper-bound the initial free field energy. The four-level normal-ordered vertex satisfies $V\ge -150$ by completing the square at vacuum variance five. During the command its contribution $g_s q^2 V$ gives

$$
 U(a q^2/2-q)\le F,\qquad a=1-300g_s/U .
$$

Entry costs $U/2$. The total clock withdrawal after exit is $U q_f$, and $q_f\le(1+\sqrt{1+2aF/U})/a$ for $a>0$. Thus sufficient conditions for positive reserve throughout both jumps are

$$
 p_0>U/2,\qquad 0\le g_s < \frac U{300}\left(1-\frac{2U(p_0+F)}{p_0^2}\right).
$$

For **g_limit** take $p_0=B-C$, $F=C+1/2$ with $C$ the radial cap, since $K\ge-1/2$. The column **canonical_floor_at_04** checks the same spring bound at coupling 0.04 using the conditional canonical cap instead. For **endpoint_g_limit** use the recorded released energies $p_0=B-K-F$ and $F=$ **free**. The table gives lower bounds on the remaining momentum at $g_s=0.04$ and, conditional on the saved endpoints, $g_s=0.11$. These tests cover the command even if recoil prevents a reset. They give no accuracy guarantee for weak-coupling expansions at those couplings.

## Remaining conformal time

For $x=1/R$ the expanding radiation continuation gives

$$
 \Delta\eta=\int_0^{1/4}\frac{dx}{\sqrt{17/64-x^2+(m_4+9c/4)x^4+c^2x^8}} .
$$

The [integer rectangle bounds](../HDBLAST_PROBE_20261229/clock.py) place all horizons between 0.50045 and 0.50047. Subtracting release and one period leaves at least **delay15** or **delay20**. A delay of 0.16 fits period 0.15. For period 0.20 only delays below about 0.15046 can finish. These trials use separate preparations.

Run **python3 -IB budget.py** to check the table or append **--write** to regenerate it. The bounds use the recorded decimals, with rational arithmetic and outward rounding. They apply to exact evolution at the stated initial energies on the indicated spaces. Errors in the simulated wall, launch or endpoint energies remain separate. The assumed clock reassigns available wall energy. No mechanism is given for that conversion in the original bulk solution, and paying for a coherent excitation does not establish thermalization.
