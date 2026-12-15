# Bounding the part of the Dirac spectrum above the computed band

[Study guide](README.md) · [Dirac probes](dirac.md) · [Moment criterion](proof.md) · [Calculation](uv.py) · [128 comparisons](uv.csv)

**A third rotation gives a bound proportional to $k^{-8}$ on positive occupation changes at high momentum.** This suffices for both moments in the repeated-burst test. We retain the same twice-rotated particle definition as in the numerical study. The additional rotation is a tool for bounding the omitted tail.

Combining the calculated band with the tail ceiling gives $\gamma_2<1.001$ and $\gamma_4<1.926$ across 64 turns on each of the two prescribed, freely expanding backgrounds. The ceiling above the cutoff is analytic given the background. The band integrals and background states are numerical, without interval certification. These checks concern stable probes. They cannot establish the same estimates for a gas with decay and backreaction, or identify production over an entire arc with an impulse at its zero.

## 1. Use the adiabatic frame to bound a transition

Use the [probe conventions](dirac.md) and define $d\eta=d\sigma/W$, $W=a/K_1$, $D=d/d\eta$, $q=\mu W S$. The conformal Hamiltonian is $q\sigma_z+k\sigma_x$. The instantaneous angle is $\theta_0=\pi/2-\arctan(q/k)$ for $k>0$, and the frequency is $\Omega_0=\sqrt{k^2+q^2}$. Multiplying the original Hamiltonian and the time derivative by the same factor preserves all successive adiabatic angles.

Each basis rotation produces an off-diagonal term of magnitude $|D\theta_j|/2$ in the rotated Hamiltonian. Diagonalize again with an angle and frequency

$$
 \theta_{j+1}=\pm\arctan\left(\frac{D\theta_j}{2\Omega_j}\right),
 \qquad \Omega_{j+1}=\Omega_j\sqrt{1+\left(\frac{D\theta_j}{2\Omega_j}\right)^2}.
$$

The signs follow the choice of alternating axes as in the [earlier basis calculation](../HDBLAST_CROSSING_20261215/mode.md). Only absolute values enter below. On an interval $[l,r]$ the transition amplitude between opposite $B_2$ levels is bounded by

$$
 A(l,r)=\tfrac12\left(|\theta_3(l)|+|\theta_3(r)|+
                         \int_l^r |D\theta_3|\,d\eta\right).
$$

Indeed each endpoint change to or from $B_3$ mixes levels by at most $|\sin(\theta_3/2)|$. In the $B_3$ frame, remove the diagonal phases. The change of either spinor component in absolute value is bounded by the integral of the remaining off-diagonal magnitude, since the other component has magnitude at most one.

Let $A_j$ bound the transition amplitude over the single interval ending at turn $j$ and $B_{j-1}$ the amplitude from preparation to the preceding turn, with $B_0=0$ here. In this paragraph $B$ denotes an amplitude bound. By unitarity, $\sqrt{n_j}\le\sqrt{n_{j-1}}+A_j$ and $\sqrt{n_{j-1}}\le B_{j-1}$. Consequently

$$
 [n_j-n_{j-1}]_+\le 2 B_{j-1}A_j+A_j^2 .
$$

Using the shorter single-interval amplitude in this step is important. Bounding the new occupation alone can be much looser.

## 2. Bound the mass derivatives on each interval

Split every turn interval into 16 equal subintervals in $\sigma$. Primes in this section mean $d/d\sigma$. Set $Y$ to $y$ at the left endpoint of a subinterval and $W_+$ to $W$ at its right endpoint. The expansion gives $0<y\le Y$, $0<W\le W_+$, $-3y^2\le y'\le0$. The scalar satisfies $S^2+U^2\le Y^2$. The conformal duration is bounded by the $\sigma$ duration divided by the left endpoint value of $W$.

Since $Dq=\mu W^2(U+yS)$ and $D^2q=Aq$ with $A=W^2F$ and $F=-1+2S^2-U^2$, the following bounds on $|F|,|F'|,|F''|$ follow by differentiation. In particular $F'=6SU+6yU^2$.

$$
 f=1+2Y^2,\quad f_1=3Y^2+6Y^3,\quad
 f_2=6(Y^2+1.5Y^3)+18Y^4+12Y(Y+3Y^2).
$$

For $|A|,|DA|,|D^2A|$ use

$$
 a_0=W_+^2 f,\qquad
 a_1=W_+^3(2Y f+f_1),\qquad
 a_2=W_+^4(6Y^2 f+5Y f_1+f_2).
$$

Here $D^2A=W^4[(6y^2+2y')F+5yF'+F'']$. Bounds $q_r\ge|D^r q|$ are then

$$
 q_0=\mu W_+Y,\quad q_1=\mu W_+^2Y\sqrt{1+Y^2},\quad
 q_2=a_0 q_0,\quad q_3=a_0 q_1+a_1 q_0,\quad
 q_4=a_0 q_2+2a_1 q_1+a_2 q_0.
$$

In these formulas the subscript on $q$ denotes a derivative bound, unrelated to the initial charge parameter of a history.

## 3. Propagate positive Taylor coefficient bounds

At each point of the subinterval majorize the absolute Taylor coefficients of the increment of $q/k$ by the polynomial $X(z)=\sum_{r=1}^4 q_r z^r/(k r!)$. We only use derivatives through fourth order. For any such increment bound $X$ define, truncating products to the available order,

$$
 P(X)=\sum_{r=1}^4 X^r/r,\qquad Q(X)=1+\sum_{r=1}^4 X^r .
$$

These bound the increment of the arctangent and the whole series of the inverse square root $(1+x^2)^{-1/2}$, respectively, about **any real** initial argument $x$. For the arctangent, writing it as a difference of logarithms of $1\pm ix$ gives a bound $1/r$ on coefficient $r\ge1$ since $|1\pm ix|\ge1$. For the inverse square root, factor into $(1\pm ix)^{-1/2}$. Absolute coefficients of each series are bounded by those of $(1-z)^{-1/2}$, whose square has every coefficient equal to one.

Start with $T=P(X)$ for the increment of $\theta_0$ and $V=Q(X)/k$ for $1/\Omega_0$. At each of three rotations form $R=(dT/dz)V/2$, decreasing the available order by one. After the first and second rotations use $T=P(R-R(0))$ and $V=VQ(R-R(0))$. At the third, $R(0)$ bounds $|\theta_3|$ and its linear coefficient bounds $|D\theta_3|$ by $|\arctan x|\le|x|$ and $|(\arctan x)'|\le1$.

Every coefficient is nonnegative as a polynomial in $1/k$. The initial $T,V$ have minimum inverse power one. Each rotation increases the minimum power in the angle by at least one. Thus both third-rotation bounds at $k\ge z_0$ are at most their values at $z_0$ times $(z_0/k)^4$. This argument bounds derivatives at real times. It needs no convergence of a Taylor series over a finite time interval.

## 4. Integrate the tail

Starting at $k=8$, use 32 geometric intervals per factor of two through $k=256$, followed by the interval to infinity. On $[l,r]$ in momentum, evaluate the upper bound $C_j(l)=2 B_{j-1} A_j+A_j^2$ from the preceding steps at $l$. It follows that

$$
 \int_l^r k^\ell [n_j-n_{j-1}]_+\,dk
 \le C_j(l)\,l^{\ell+1}\frac{1-(l/r)^{7-\ell}}{7-\ell},
 \qquad \ell=2,4 .
$$

Divide the sum by $b_j^{\ell+1}$ to convert to the local momentum coordinate $\kappa=k/b_j$ and by the corresponding moment of $\exp(-\pi\kappa^2/2)$. The resulting **tail2** and **tail4** in [uv.csv](uv.csv) add to **I2** and **I4** from [dirac.csv](dirac.csv). At the first turn only, multiply these sums by $2^{(\ell+1)/2}$ to use the narrower initial Gaussian. This gives **gamma2** and **gamma4** in the convention of [the kinetic bound](proof.md). Most of the fourth-moment ceiling at late turns is due to the tail estimate. The calculation does not imply that the tail is populated that strongly.

Run `python3 -I -B uv.py` after the Dirac calculation, or append `--write` to regenerate the table. The replay checks that the upper bounds decrease under joint refinement from 8 time subintervals and 16 momentum intervals per octave.
