# The current cannot suppress the first amplification

The four incident files prescribe a scalar drive on a contracting shell. They prescribe **no electric pulse**. Starting with only the small magnetic seed of the [growth calculation](onset.md), the coupled equations force an electric response. Here we supply the missing current estimate for that calculation. It is independent of a local formula for particle creation.

## 1. Statement and assumptions

Use the [two-wave initial data](../HDBLAST_AFTER_CONTACT_20261213/history.md) with either placement of maxima, either incident signal at either resolution, either contact gap convention, $|x_0|^2=10^{-35}$ and $y_0=0$. The two curl harmonics are positive, 3 and 12. The trial charge is $q=.303$ in the same model units. Keep the canonical ball of fixed radius $10^8\le K\le2.5\times10^{10}$, allowing $4\times10^6\le K$ when the maxima are separated.

Use the original prepared graph with [logarithmic subtraction](../HDBLAST_INITIAL_STATE_20261213/logshell.md) or the [static calibration](../HDBLAST_AFTER_CONTACT_20261213/calibration.md) fixed at contact. The estimate also permits the [oscillation graph](../HDBLAST_AFTER_CONTACT_20261213/match.md) with its original logarithmic subtraction. Use only the combinations for which the prior contact and early shell estimates have been established. In all of these cases $D_0=1-Z_E\in[.96,1]$, a constant. No fermions move between sites, feel a magnetic force or collide.

Let $t$ in this note be conformal time $\eta$, and put $T=550000$, $W(t)=\int_0^t|g||x|\,ds$, $W_*=W+10^{-21}$. Stop at the earlier of $T$ and $W=10^{-7}$. The unmodified projected current obeys
$$
 \boxed{\left|\int_0^t\mathcal J\,ds\right|<.28 W_*(t).}
$$
Thus the [conditional growth comparison](onset.md) applies through each of its three thresholds. In particular $W=10^{-7}$ occurs by **547000** for every initial magnetic direction, and by **316000** if the full seed is in harmonic 12. At that crossing $|y|>3.889\times10^{-8}$, and in the short-only case $|y_{12}|>6.51\times10^{-8}$. The result is a lower bound on an attained strength. It does not locate a crest or show a reversal.

The [rational checks](relative.py) use the archived inputs and the earlier shell enclosures. They verify arithmetic margins. The proof has two parts. We compare with a mass-only quantum state evaluated at the current kinetic momentum, then use the integrated current to close the growth argument. This removes the large common response to contraction from the energy estimate.

## 2. A slowly varying mass acceleration

Use the [shell bounds](../HDBLAST_INITIAL_STATE_20261213/logshell.md), $m=\mu\alpha$, $.28<m<.28612$, $|m'|\le V=1.9\times10^{-11}$. We need a bound on the variation of most of $m''$, without differentiating the quantum stress. Define $E_s=V_{\rm pot}(\phi)+u^2/2$, $j=j_{\rm in}$,
$$
 P=-(a_0\alpha)^{-2}+2 E_s(2+E_s)-(1+E_s)3u^2-j^2-(j-b_su)^2,\qquad
 h=\mu\alpha^3P/\lambda^2 .
$$
Here $V_{\rm pot}$ denotes the scalar potential. The exact identity $m''=\mu\alpha^3(\dot H+2H^2)/\lambda^2$ uses a proper-time dot. The difference between $\dot H+2H^2$ and $P$ is below $10^{-8}$ by the shell density, trace and gap bounds, including the local terms. In particular
$$
 |h|\le1.5\times10^{-15},\quad \operatorname{Var}(h)\le8\times10^{-15},\quad
 |m''-h|\le1.5\times10^{-26},\qquad |m''(0)|<10^{-19}.
$$
For the variation, the four piecewise linear inputs give $\operatorname{Var}(j)<18$. The earlier total variations of $g$ and monotonicity of $\alpha$ give $\operatorname{Var}(u)<.19$ by $u=\lambda g/(B\alpha)$. Before time 20000 use $|u|<.0095$ and $|db_s/d\phi|\le154\times10^6$. Thereafter $\phi$ is positive and increasing by the [time bins](onset.md), and $0<b_s<151$ is decreasing. Thus $\operatorname{Var}(b_s)<217$. The variation of $E_s$ is below $.05$ by $|V_{\rm pot,\phi}|<30$ and $|u|<.168$. Product bounds now give $|P|<1000$ and $\operatorname{Var}(P)<5500$. The factor $\alpha^3$ varies by less than $1-.9999^3$. At contact $j=u=\phi=0$.

## 3. Reference state at a fixed momentum

Let $\Gamma$ be the four Hermitian Dirac matrices from the [energy calculation](../HDBLAST_INITIAL_STATE_20261213/uv.md), and $\beta=\Gamma_4$. Use $H=\Gamma(k,m)$ for the Dirac Hamiltonian in the remainder of this note, $\omega=\sqrt{|k|^2+m^2}$, $N=(I-H/\omega)/2$, $P_+=I-N$, and $\Pi$ the Euclidean projection perpendicular to $(k,m)$. Matrix norms below are Hilbert–Schmidt, except where indicated.

Hold $k$ fixed. Evolve a rank-two reference projector $\bar C'=-i[H,\bar C]$ using exactly the same mass history as the actual solution. At contact take the graph with only the first slope $J=P_+\beta N m'(0)/(4i\omega_0^2)$. The reference exists for all real $k$, including those just outside the integration ball. It does not source the shell. Write $S=\bar C-N$. We will use
$$
 \|S\|\le10^{-11}/\omega^2,\qquad
 \|\partial_k S\|\le1.3\times10^{-8}/\omega^2,                 \tag{1}
$$
where the derivative is in any unit direction.

Here are details controlling that derivative over the long interval. Let
$$
 B_1=[H,\beta]/(8i\omega^3),\qquad B_2=\Gamma(\Pi e_4)/(8\omega^3).
$$
Then $i[H,B_1]=\Gamma(\Pi e_4)/(2\omega)$ and $i[H,B_2]=-B_1$. Write $S=m'B_1+hB_2+R$. Its residual satisfies
$$
 R'=-i[H,R]-(m''-h)B_1-(m')^2\partial_mB_1-h'B_2-hm'\partial_mB_2.
$$
For derivatives of order zero, one and two in arbitrary unit directions of $(k,m)$ the respective majorants are
$$
 B_1:\ (1/2,2,12)\omega^{-2-j},\qquad
 B_2:\ (1/4,2,18)\omega^{-3-j},
$$
using entry $j=0,1,2$. Indeed the numerator of $B_1$ is linear. For $B_2$ write $\Pi e_4=e_4-\hat h_D(\hat h_D\cdot e_4)$ with $\hat h_D=(k,m)/\omega$. The first and second derivatives of the unit direction have norms bounded by $1/\omega$ and $3/\omega^2$.

For $j_0=8\times10^{-15}$, the contact projector differs from $N+J+J^\dagger$ by at most $4j_0^2/\omega_0^4$, with momentum derivative bounded by $100j_0^2/\omega_0^5$. To see this, $J^\dagger J=d N$, $JJ^\dagger=d P_+$ by the Clifford identities with $d=(m'(0))^2|k|^2/(16\omega_0^6)$. The projector is $(N+J+J^\dagger+dP_+)/(1+d)$ and $J+J^\dagger=m'(0)B_1$. Use $d\le j_0^2/\omega_0^4$ and $|\partial_k d|\le8j_0^2/\omega_0^5$.

Unitary conjugation preserves the matrix norm. All earlier frequencies at fixed $k$ are at least the terminal $\omega$ by contraction. Multiplying by $\omega^2$, the initial and integrated source terms give the following bound with $h_b=\sup|h|$, $h_v=\operatorname{Var}(h)$ and $e_m=\sup|m''-h|$:
$$
 r_*=\frac{4j_0^2}{.28^2}+\frac{h_b}{4(.28)}+\frac{T e_m}{2}
 +\frac{2TV^2+h_v/4}{.28}+\frac{2T h_b V}{.28^2}<1.1\times10^{-14}.
$$
Differentiating the residual equation adds a commutator with $\partial_k H$ of operator norm one. It costs at most $2Tr_*$ after the same weighting. The other derivative terms are bounded by the next entries of the derivative table, as evaluated in the checker, proving (1).

The reference spatial current has a stronger boundary estimate. At $|k|\ge3\times10^6$ the same calculation replacing $.28$ in $r_*$ by $3\times10^6$ and adding $h_b/(4\cdot3\times10^6)$ bounds $\omega^2\|S-m'B_1\|$ by the checker's edge constant. The trace of $m'B_1$ against any spatial Clifford matrix vanishes. The spatial current from $S$ is odd by reflection $k\mapsto-k$ and conjugation by $\beta$. Thus over a ball translated by the local impulse $F$, $|F|\le.22$, its integral $j_b$ satisfies
$$
 |j_b|\le10^{-20}|F|.
$$
Differentiate the integral under translation along $F$. On the boundary use $|k|\ge K-.22\ge3K/4$, area $4\pi K^2$ and trace factor two. The measure is $d\nu=q^2d^3k/(2\pi)^3$ throughout.

## 4. Positive relative energy

At a site with wave matrix $\mathcal P$, put $Y=\mathcal P y$, $F=\int Y$, $k=p+F$, $|p|\le K$. Write $C$ for the actual occupied projector and $G=C-\bar C(k,t)$. It obeys
$$
 G'=-i[H,G]+\frac{\Gamma(\Pi(Y,0))}{2\omega}-(Y\cdot\nabla_k)S.
$$
Denote the joint momentum integral and normalized spatial average by brackets and define
$$
 D_r=\langle\omega\operatorname{tr}G^2\rangle,\qquad
 L=\sqrt{D_0|y|^2+2D_r}.
$$
At contact $L<10^{-25}$. The distance in operator norm between graph projectors is at most the difference of their slopes. Use trace dimension four, $|y'_0|<3\times10^{-26}$ and spatial multipliers bounded by two. The mass correction starts at $|p|\ge10^6$, so its weighted integral of $\omega^{-6}$ costs at most $\kappa/(2\cdot10^{12})$ after weighting by $\omega$, $\kappa=q^2/(2\pi^2)$. The checker includes the norm conversion.

On $|F|\le.22$ we use the larger centered ball $|k|\le K+1$. There
$$
 \int\omega^{-3}d\nu<.35^2,\qquad \int\omega^{-5}d\nu<.141^2 .
$$
Use $\operatorname{asinh}((K+1)/m)<26$ and $\int_0^\infty r^2(r^2+m^2)^{-5/2}dr=1/(3m^2)$. Thus the momentum norms $\|\sqrt\omega\,\partial_k S\|_2$ and $\|S/\sqrt\omega\|_2$ are bounded by $s_1=4.6\times10^{-9}$ and $s_0=1.5\times10^{-12}$, respectively, at each site.

The crucial cancellation follows from the two projector identities,
$$
 \operatorname{tr}[(H/\omega)G]=\operatorname{tr}G^2+2\operatorname{tr}(GS).
$$
Indeed each projector $C$ satisfies $\operatorname{tr}[(H/\omega)(C-N)]=\operatorname{tr}(C-N)^2$. Differentiate $D_r$. The derivative of the frequency weight is $(k\cdot Y+mm')/\omega$. Its electric part multiplying $\operatorname{tr}G^2$ cancels the parallel term in the equation for $G$ by the displayed identity. The remaining mass contribution is nonpositive. Adding the wave derivative cancels $\langle\operatorname{tr}\Gamma(Y,0)G\rangle$. With $J_b$ the spatial projection of $j_b$, this gives
$$
 \tfrac12(L^2)'\le |y|(|g||x|+|cx|+|J_b|)
            +2(s_0+s_1)|y|\sqrt{D_r}.
$$
We used $\|\mathcal P y\|_{L^2(\mathrm{space})}=|y|$, so $|J_b|\le10^{-20}\int_0^t |y|\,ds$. For the restoring term the [initial drift and scalar bounds](onset.md) give $\int |cx|<4.36\times10^{-22}+10^{-7}W$. Divide by $L$ (or regularize at zero), integrate, and take the supremum on each prefix. The coefficient multiplying $\sup L$ on the right is at most
$$
 a=T\sqrt{2}(s_0+s_1)/\sqrt{.96}+10^{-20}T^2/.96<1 .
$$
Consequently
$$
 L<1.05 W_*,\qquad |y|<1.08 W_*,\qquad \sqrt{D_r}<.744 W_* .              \tag{2}
$$
At $W\le10^{-7}$ this gives $|y|<1.1\times10^{-7}$ and $|F|\le3.61T\sup|y|<.22$. A first exit at $.22$ is impossible. This step does not use a small-current assumption.

## 5. Integrate the current before taking absolute values

For a unit modal test vector let $b$ be its image at a site under $\mathcal P$, with fourth component zero. Thus $\|b\|_{L^2(\mathrm{space})}=1$ and $|b|\le3.61$. Put
$$
 R_b=[H,\Gamma(b)]/(4i\omega^2),\qquad i[H,R_b]=\Gamma(\Pi b),\qquad
 Q_b=\langle\operatorname{tr}R_b G\rangle .
$$
Then $\|R_b\|=|\Pi b|/\omega$, $\|R_b'\|\le |b|(|Y|+|m'|)/\omega^2$ by differentiation of $(k,m)/\omega^2$, and $\operatorname{tr}R_b\Gamma(\Pi(Y,0))=0$ by Clifford symmetry. The centered angular average gives
$$
 \langle\|R_b\|^2/\omega\rangle
 \le\kappa\left(\tfrac23\cdot26+\tfrac19\right)<.286^2
$$
using $1-r^2/(3\omega^2)=2/3+m^2/(3\omega^2)$. Thus $|Q_b|\le.286\sqrt{D_r}$.

Differentiate $Q_b$ and restore the parallel part of $\Gamma(b)$ using the projector identity. The tested raw current differs from $Q_b'$ by at most
$$
 \frac{3.61}{2m}D_r+2(3.61)s_0\sqrt{D_r}
 +.141(3.61|y|+V)\sqrt{D_r}+.286s_1 |y|+|J_b| .              \tag{3}
$$
The first term uses $\sup |k|/\omega^2=1/(2m)$. The next is the cross term with $S$. The derivative of $R_b$ gives the third term. The fourth uses the derivative of the reference projector correction, with spatial Cauchy–Schwarz for $Y$.

To integrate (3), allow provisionally $\left|\int_0^t\mathcal J\right|\le.30 W+10^{-19}$ starting at $t=20000$. The [growth argument](onset.md) then gives $W'/W>4.4\times10^{-6}$ from that time until a first equality. For shorter prefixes use monotonicity alone. On either type of prefix,
$$
 \int_0^t W_*^2\,ds\le
 \left[\left(20000+\frac1{8.8\times10^{-6}}\right)10^{-7}+2T\,10^{-21}\right]W_*(t)
 <.0134 W_*(t).
$$
In particular the estimate at 20000 requires no provisional bound. With (2), both endpoint terms and the time integral of (3) cost less than $.28 W_*$. This starts and strictly improves the provisional inequality, excluding a first equality. The bound holds for every unit test vector and hence for the current vector itself. This closes the two comparisons without extending the linear response to the nonlinear regime.

## 6. The final 20 units before the crossing

Let $t_*$ be the first $W=10^{-7}$, and choose the fixed modal unit direction $z=Z(t_*)/|Z(t_*)|$ of the integrated drive in [the growth proof](onset.md). We have $|Z(t_*)|\ge10^{-7}/1.45$. Equations (2) and the growth bound give
$$
 |x|\le|x_0|+c_{12}\int_0^{t_*}|y|\,ds<1.52\times10^{-10}.
$$
Here $\int W\le(20000+1/(4.4\times10^{-6}))10^{-7}$ as above. Over the last 20 units $Z$ moves by at most $20(1.87)(1.52\times10^{-10})$. Subtracting (2) of the growth proof from the projected drive gives $z\cdot y>3.25\times10^{-8}$ throughout those 20 units. The crossing lies more than 20 units after the early interval by the same drive bound. This supplies the input for the [low-momentum energy test](low.md).

All bounds here stop at the first drive threshold. None determines a final temperature, an asymptotic particle count or a cutoff-independent cosmological observable.
