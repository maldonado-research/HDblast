# How long can a local fit last?

[Study](README.md) · [Inputs](jets.csv) · [Verification](transport.py) · [Results](transport.csv) · [Separate mixed-derivative test](compatibility.md)

## The hypothesis under test

Take the full round bulk matter stress of the HDblast model on the smooth side of the receiver. Suppose a perfect fluid with rest pressure equal to rest energy density and a massless gas reproduce it throughout an open region next to the wall. Both must live in the same five-dimensional metric. The trace of the gas vanishes. Thus the value **and gradient** of the fluid rest density $s=L/3$ are fixed wherever the total stress is fixed. The calculation below needs only a traceless remainder obeying the null energy condition, apart from the tighter particle test at the end.

The shell carries its own tension and matter. They enter the geometry but are excluded from the smooth bulk stress, as is the cosmological term. Use the [junction conventions](radial.md) with outward normal $n$ pointing from the gap to the receiver, opposite to the inward probe coordinate of the earlier echo experiment. Use AdS units. With $U$ the wall velocity, $k=U\log r$, $\sigma=n\log r=9/8+\rho$, and $a=n\cdot\nabla_U U=\sigma-3(\rho+p_{\rm wall})$, write the radial fluid velocity and perpendicular spacelike vector as

$$
 u=C U+S n,\qquad w=S U+C n,\qquad C=\cosh\chi,\quad S=\sinh\chi .
$$

The signed rapidity $\chi$ can vary. The fluid stress is $X^{ab}=2s u^a u^b+s g^{ab}$. Put $f^b=\nabla_a X^{ab}$, $Q=-u\cdot f$, $B=w\cdot f$. For separate bulk conservation all three are zero. Boundary reflection and energy transfer at the wall may still occur.

## A forced equation along the wall

Extend the orthonormal frame locally in the radial plane and set $\omega(V)=n\cdot\nabla_V U$, $D_V=V\chi+\omega(V)$. The radial part of the velocity derivative is $\nabla_V u=wD_V$. The three angular directions contribute $3u\log r$ to the divergence. For $\ell=\tfrac12\log s$ the energy and momentum projections give

$$
 D_w=-u\ell-3u\log r+\frac{Q}{2s},\qquad
 D_u=-w\ell+\frac{B}{2s}.
$$

Form $C D_u-S D_w=D_U$. This eliminates the unknown normal derivative of the rapidity and the time derivative of the density. Write $f^0=-U\cdot f$, $f^n=n\cdot f$ and $m=\sinh(2\chi)U+\cosh(2\chi)n$. Then $CB-SQ=m\cdot f=\cosh(2\chi)f^n-\sinh(2\chi)f^0$. Hence

$$
 \boxed{\dot\chi=F+3S(Ck+S\sigma)+\frac{m\cdot f}{2s}},
 \qquad F=-a-\frac{ns}{2s}.
$$

Dots on the wall are proper-time derivatives. This relation assumes a regular fluid up to the one-sided boundary. The [second test](compatibility.md) supplies an interior alternative.

## A bound without fitting an initial speed

Write the total frame components as $E=T(U,U)$, $P=T(n,n)$ and $j=-T(U,n)$. Positivity of the remainder contracted twice with $U\pm n$ implies $2s\exp(\mp2\chi)\le E+P\mp2j$. In particular, with $s>0$,

$$
 e^{2|\chi|}\le D=\frac{E+P+2|j|}{2s}.
$$

**Conditional proposition.** Suppose these bounds hold throughout a proper-time interval,

$$
 D<1.7,\qquad F<-12,\qquad 0<k<0.5,\qquad 0<\sigma<1.13 .
$$

Then $|\chi|<0.27$ since the first four terms of the series for $e^{0.54}$ exceed 1.7. With $d=1.7$, the maximum upward correction from expansion and motion is bounded by

$$
 3S(Ck+S\sigma)\le \frac34\left[0.5(d-d^{-1})+1.13(d+d^{-1}-2)\right]<1.
$$

Thus a separately conserved match requires $\dot\chi<-11$. It cannot last as long as $0.54/11<0.050$. This bound permits arbitrary initial radial velocity. For a match with exchange over $\Delta\tau>0.35$, integration instead requires

$$
 \int \frac{m\cdot f}{2s}\,d\tau>11\Delta\tau-0.54>3.31.
$$

This is a dimensionless, density-weighted integral of the force projected onto the unit spacelike direction $m$. Energy transfer contributes when the fluid moves. For pure momentum exchange in the fluid rest frame, $Q=0$ and $m\cdot f=f^n$. In general the same lower bound applies with the numerator replaced by $1.145|f^n|+0.556|f^0|$ using $e^{2|\chi|}<1.7$. The gas must carry the opposite four-force if the total stress is conserved. A force supported only on the distributional wall cannot supply this smooth bulk term. The inequality is necessary and gives no guarantee of a consistent collision model. It is also a sensitivity test. With the same bounds on the geometry and $D$, even replacing $F<-12$ by $F<-3$ gives $\dot\chi<-2$ without exchange, allowing less than 0.27 in time.

## Numerical inputs and a second integration

The inequalities hold at every one of the 5,732 saved events and for all four estimates of $ns$ in the [normal derivative check](radial.md). The [replay](transport.py) checks the inequalities with rational arithmetic on the printed decimals. They therefore also hold for linear interpolation of the bounded quantities $D,F,k,\sigma$ between the nodes. Those interpolants need not themselves solve Einstein's equations. No continuum enclosure of the underlying PDE is inferred. The bounds were chosen after inspecting the original two resolutions.

For a massless particle remainder its wall-frame energy and normal pressure are $E-s\cosh(2\chi)$ and $P-s\cosh(2\chi)$, and its flux is $j-s\sinh(2\chi)$. Requiring squared flux at most energy times pressure and using the [local cone construction](local.md) gives the allowable interval on these inputs

$$
 \chi_c=\tfrac12\operatorname{arctanh}\frac{2j}{E+P},\qquad
 |\chi-\chi_c|\le\tfrac12\operatorname{arcosh}
 \frac{EP+s^2-j^2}{s\sqrt{(E+P)^2-4j^2}}.
$$

The check verifies the residual pressure stays positive at both endpoints. The residual energy exceeds it by $E-P>0$. The angular stress is correct by tracelessness. The elastic-gas assignment in the [boundary analysis](exchange.md) lies inside this interval point by point.

Start at the largest allowed rapidity at the first saved radius at or above four. For continuous coefficients the scalar ODE preserves order by uniqueness. Thus once this trajectory falls below the allowed interval, every trajectory starting lower also fails. Integrate with classical fourth-order Runge–Kutta, linear interpolation of $k,\sigma,F$ in proper time and no exchange. Using the wave-equation estimate of $ns$, the first sampled violation is near $R=4.05$ in all six histories. The [table](transport.csv) gives first **sampled** crossings, the latest sampled crossing radius over four derivative estimates, and the largest rapidity change on quadrupling integration steps up to the first failure. No exact crossing time is claimed.
