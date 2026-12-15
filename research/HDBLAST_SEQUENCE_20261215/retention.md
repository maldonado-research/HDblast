# Can subsequent oscillations undo the dilution?

[Study guide](README.md) · [Proof of the early bounds](proof.md) · [80 limits](retention.csv) · [Algebra and checks](retention.py)

**Once the field has reached zero 37 in the early model, the excess under hypothetical complete conversion stays below 0.10.** For later times this conclusion needs no Gaussian spectrum, no lower bound on the energy extracted per crossing and no fixed sign of particle creation. It follows from a quantity that can only increase under the equations below. Even a later return of particle energy to the field at a mass zero is allowed.

The hypothesis about the first 36 passages still matters. It supplies a bound on the state at zero 37. The later argument does not explain how to convert the energy or predict when a hot visible universe forms.

## 1. A quantity that agrees with the radiation budget at every zero

Use [kinetic units](../HDBLAST_CROSSING_20261215/kinetic.md) and the signed field $S$, with prime denoting $d/d(m_\phi t)$. Let $y=H/m_\phi>0$ and $a'=ya$. Write $r$ for the total nonhidden density. The hidden comoving energy $w$ is constant. The scalar, its gas of particles and visible light obey

$$
 S'=U,\qquad U'=-S-3yU-F,\qquad
 y^2=r+w/a^4,\qquad r=S^2+U^2+\rho_\psi+\rho_v .
$$

Assume nonnegative densities, $0\le3p_\psi\le\rho_\psi$, visible pressure $\rho_v/3$, total energy conservation and the trace identity $2SF=\rho_\psi-3p_\psi$. This identity holds for a kinetic gas with mass proportional to $|S|$. It is stronger than a sign condition on the extra force. With the ordinary flat Friedmann equations,

$$
 y'=-3U^2-\tfrac32(\rho_\psi+p_\psi)-2(\rho_v+w/a^4)\le0,
 \qquad y'+2y^2=2S^2-U^2+SF.
$$

Allow energy-conserving changes of the velocity and occupation numbers at isolated zeros with continuous $a,y$. Between them assume regular evolution. In particular, decays of the gas to radiation are allowed. Define

$$
 \boxed{\mathcal J=a^4\left[y^2+2ySU+(y^2+U^2)S^2-\tfrac12 S^4\right].}
$$

The ordinary quantity $a^4 y^2$ can fall during part of an oscillation. The extra terms vanish whenever $S=0$, including on both sides of an instantaneous redistribution.

## 2. Exact cancellation of the oscillating terms

First differentiate the two leading terms. The gas force drops out because its work and trace have the same coefficient,

$$
 \frac{[a^4(y^2+2ySU)]'}{a^4}
 =2yS^2+2(y'+y^2)SU .
$$

Differentiating $(y^2+U^2)S^2$ inside the same factor $a^4$ adds

$$
 2(y^2+U^2)SU + S^2[4y(y^2+U^2)+2yy'-2SU-6yU^2-2UF].
$$

Use $y'+2y^2=2S^2-U^2+SF$ and include the derivative of $-a^4 S^4/2$. This yields

$$
 \boxed{\mathcal J'=2a^4yS^2(1+S^2-2U^2+SF)
 \ \ge\ 2a^4 y S^2 (1-2y^2).}
$$

Thus $\mathcal J$ cannot decrease from any time at which $y\le1/\sqrt2$. All 40 strong-drag inputs already satisfy this condition at their first zero. At any two successive zeros $i,j$, the nonhidden comoving budgets obey $a_j^4r_j\ge a_i^4r_i$ by subtracting the same $w$. The ratio $\Delta_{\rm flash}=B_\nu w/(a^4r)$ therefore cannot increase **when sampled at zeros**. The statement is exact for the model and uses no averaging over cycles.

## 3. Between zeros

Since $2|SU|\le r$ and $(y^2+U^2)S^2\le y^2 r$ (use $S^2\le y^2$ in the second term), we have

$$
 a_i^4r_i=\mathcal J_i-w\le\mathcal J-w\le a^4 r(1+y+y^2).
$$

At every later time, including a possible terminal conversion before the next zero,

$$
 \boxed{\Delta_{\rm flash}(t)\le(1+y_i+y_i^2)\,\Delta_{\rm flash}(t_i).}
$$

The factor accounts for oscillations between crossings. The raw ratio need not decrease continuously. Provided the assumptions hold, the bound also applies if the field ceases crossing zero.

For a certified interval $a_i\ge a_-$ and $d_-\le\Delta_i\le d_+$ from [the early analysis](proof.md), use $y_i\le\sqrt{w(1+B_\nu/d_-)}/a_-^2$. Here $B_\nu=(4/7)(10.75)(10.75/106.75)^{1/3}$. Across the 40 histories the largest upper bounds, rounded upward, are

| Starting zero | $y_i$ | Excess at later zeros | Excess at any later time |
|---:|---:|---:|---:|
| 37 | 0.008877 | 0.098373 | 0.099253 |
| 65 | 0.004982 | 0.067450 | 0.067788 |

These use the early moment conditions only through the starting zero. The [coherent mode probes](dirac.md) show why it would be risky to assume the Gaussian pointwise envelope forever. A failure of the kinetic trace identity is a different issue and can invalidate the later result itself.

**What fraction must ultimately be visible?** Suppose the remaining energy is converted at a later time and a fraction $v$ of the entire nonhidden budget, including any light already present, ends in the visible thermal bath. Assume the rest is decoupled conformal radiation and use the original ideal visible entropy convention. Then

$$
 \Delta_{\rm final}=\frac{\Delta_{\rm flash}+B_\nu(1-v)}{v}.
$$

A sufficient condition for 0.10 is $v\ge(B_\nu+d_{\rm any})/(B_\nu+0.10)$, where $d_{\rm any}$ is the last column. For a conversion at or after zero 65, **98.92%** suffices across the 40 histories. It is a conservative sufficient fraction. Further expansion with energy stored in the field can reduce the requirement. The [late example](late.md) starts with a different history.

## 4. Extension to a potential close to quadratic

Consider a normalized potential $W(S)$, $W(0)=0$, and replace $S^2$ in the density by $W$ and $-S$ in the velocity equation by $-W_S/2$. Keep the gas trace law. The second Friedmann identity now reads $y'+2y^2=2W-U^2+SF$. Set

$$
 T=4W-SW_S,\qquad B(S)=\int_0^S uT(u)\,du .
$$

Replace only the subtraction $S^4/2$ in $\mathcal J$ by $B(S)$. The same differentiation gives

$$
 \mathcal J'=a^4 y\,[T+2S^2(2W-2U^2+SF)-4B].
$$

If $|W_S-2S|\le2\epsilon|S|$ throughout the sampled range and the intervals back to zero, then $(1-\epsilon)S^2\le W\le(1+\epsilon)S^2$, $(2-6\epsilon)S^2\le T\le(2+6\epsilon)S^2$ and $0\le B\le(1+3\epsilon)S^4/2$ for $0\le\epsilon\le1/5$. Consequently

$$
 \frac{\mathcal J'}{2a^4y}\ge S^2[1-3\epsilon+(1-5\epsilon)S^2-2U^2+SF].
$$

Monotonicity holds if $2y_i^2\le1-3\epsilon$. The all-time multiplier becomes $1+y_i/\sqrt{1-\epsilon}+y_i^2/(1-\epsilon)$ by bounding $S^2+U^2\le r/(1-\epsilon)$ in the previous estimate. At $\epsilon=0.01$ starting with the **same** zero-37 state bounds gives an excess below 0.099258. This extension conditions on the state at the chosen zero. A trajectory that evolved with a changed potential from the beginning needs new early bounds. The upper-half static fit alone imposes no global force condition.

## 5. Checks and scope

[retention.py](retention.py) cross-multiplies the general derivative identity and checks it with integer arithmetic at 1,280 interpolation points. The degree in each independent variable is smaller than the corresponding grid size, so this tests the polynomial identity exactly. It also checks every one of the 840 [stored simulations](cycles.csv) against the weak-coupling bounds. [cycles.cpp](cycles.cpp) integrates the displayed quadratic derivative alongside the raw stress and checks their agreement at all 7,680 subsequent zeros.

The argument does not cover arbitrary friction on the scalar away from zeros, bare masses spoiling the trace identity, anomalous quantum stress, energy injection from a bulk, or a changing hidden sector. Final conversion is a diagnostic evaluated on the state **before** that conversion. The numerical thresholds inherit numerical input errors. They are conditional on the assumed dynamics, without observational confidence levels.
