# Which energy and current survive at large momentum?

An electric pulse polarizes even the very high momentum modes of a charged field. During the pulse, measuring the energy above the instantaneous filled vacuum still leaves a contribution that grows with the momentum cutoff. Each doubling adds nearly the same amount. In the smooth incoming vacuum, one matched subtraction removes this growth from both the energy and the current. After subtraction, the contribution of the next doubled band falls by about a factor of four.

**The way the calculation starts matters.** Replacing the state at a time when the field is already active by the instantaneous vacuum leaves an extra term. For the explicit example below, the integrated current with a sharp spherical cutoff then has no limit even after the smooth-state subtraction. This distinction concerns intermediate-time quantities in a prescribed classical field. It does not establish a continuum limit of a coupled nonlinear calculation.

## Model and convention

Use the [finite-pulse study's spin blocks and physical units](https://doi.org/10.5281/zenodo.25135595). Take $L=50\times10^{-6}/(1.973269804\times10^{-16})$ in inverse GeV, $q=0.303$, $m=0.000511$ GeV, $E_0=\sqrt6(2.435\times10^{18}\ {\rm GeV})\sqrt{2\times10^{-25}}/L$ and $\Omega=\sqrt{qE_0}$. Write $\mu=m/\Omega$, $s=\Omega t$, $a=-qA_z/\Omega$, $a'=e=E/E_0$, with primes denoting $s$ derivatives. In the examples $a=T\tanh(s/T)$ and $e=\operatorname{sech}^2(s/T)$. The potential origin is fixed by $a(0)=0$.

Let $k=p_z/\Omega$ be longitudinal canonical momentum and $u=p_\perp/\Omega$ transverse momentum magnitude. Define

$$
P^2=k^2+u^2,\quad \xi=k/P,\quad \rho^2=u^2+\mu^2,\quad b=k+a,
\quad \mathbf h=(\rho,0,b),\quad \omega=|\mathbf h|,\quad \omega_0^2=P^2+\mu^2 .
$$

For each spin, the unit Bloch vector obeys $\mathbf R'=2\mathbf h\times\mathbf R$ and approaches $-\widehat{\mathbf h}$ in the remote past. Define the two integrands

$$
w=\omega+\mathbf h\cdot\mathbf R,\quad J=R_z+b/\omega,\qquad w'=eJ .
$$

They include the energy and current subtractions of the instantaneous negative level. With $C=q^2/(2\pi^2)$ for two spins, write $(r_\Lambda,j_\Lambda)=C\int_0^\Lambda P^2dP\int_{-1}^1 (w,J)\,d\xi$. Energy density is measured in $E_0^2$ and physical current density in $\Omega E_0$. The sphere is fixed in canonical momenta. Shifting the potential convention requires consistent relabeling of the cutoff and reference.

## Pointwise expansion with an error estimate

Set $\mathbf m=(-b,0,\rho)/\omega$, $x=\mathbf m\cdot\mathbf R$, $y=R_y$, $z=\widehat{\mathbf h}\cdot\mathbf R$ and $d=\rho e/\omega^2$. Differentiating the moving orthonormal basis gives

$$
x'=2\omega y-dz,\qquad y'=-2\omega x,\qquad z'=dx.
$$

The following proof assumes $a$ bounded, with $e$ and its first five derivatives bounded, integrable and vanishing at past infinity. Both Sauter profiles satisfy these hypotheses. For large $P$ the inequality $\omega\ge P-\sup|a|$ holds uniformly in angle. Put

$$
y_2=-d/(2\omega),\quad x_3=-y_2'/(2\omega),\quad
y_4=x_3'/(2\omega),\quad x_5=-y_4'/(2\omega),\quad
z_4=y_2^2/2,\quad y_6=(x_5'+dz_4)/(2\omega).
$$

The subscripts give inverse powers of $P$. For the trial vector $(x_3+x_5,y_2+y_4+y_6,-1+z_4)$ the residual in the three equations is exactly $(0,y_6',-dx_5)$ because $z_4'=dx_3$. Its integral in absolute value is $O(P^{-6})$. Indeed $d$ and its required derivatives are $O(P^{-1})$, each factor $1/\omega$ contributes another $O(P^{-1})$ even upon differentiation, and every term has an integrable pulse derivative or a factor $e$. The skew generator propagates errors without norm amplification. The exact and trial vectors have the same incoming limit, so their difference is uniformly $O(P^{-6})$.

Since $z$ stays negative at large $P$, normalization improves $1+z$ to $y_2^2/2+y_2y_4+x_3^2/2+O(P^{-7})$. Inserting this and $x$ into $w=\omega(1+z)$ and $J=(b/\omega)(1+z)+(\rho/\omega)x$ gives

$$
\begin{aligned}
w&=\frac{\rho^2e^2}{8\omega^5}
 +\frac{\rho^2}{\omega^7}\left(\frac{e'^2}{32}-\frac{ee''}{16}\right)+O(P^{-6}),\\
J&=\frac{\rho^2e'}{4\omega^5}
 -\frac{5\rho^2 b e^2}{8\omega^7}
 -\frac{\rho^2e'''}{16\omega^7}+O(P^{-6}).
\end{aligned}
$$

In particular, the current term proportional to $b e^2$ combines conduction and polarization. Its leading odd part can escape a test that integrates over both directions first. After subtracting the reference terms below, the coefficients of $P^{-4}$ in $(w,J)$ are
$-5\xi(1-\xi^2)(ae^2,2ae'+e^2)/8$.
The script separately checks this odd part at $\xi=\pm1/2$.

## Matched subtraction and the remaining angular average

Choose $g=\rho^2/(4\omega_0^5)$, independent of $s$. The two corrected integrands are
$w_*=w-e^2g/2$ and $J_*=J-e'g$. They are absolutely integrable at large $P$ and satisfy $w_*'=eJ_*$ pointwise. In integrated form,

$$
\begin{aligned}
v&=\Lambda/\sqrt{\Lambda^2+\mu^2},\\
\kappa_\Lambda&=C\int_0^\Lambda
 \frac{P^2(\mu^2/2+P^2/3)}{(P^2+\mu^2)^{5/2}}\,dP
=C\left[\frac{\operatorname{asinh}(\Lambda/\mu)-v}{3}+\frac{v^3}{18}\right],\\
r_*&=r_\Lambda-\kappa_\Lambda e^2/2,\qquad j_*=j_\Lambda-\kappa_\Lambda e'.
\end{aligned}
$$

Before this correction the logarithmic coefficients are $Ce^2/6$ and $Ce'/3$ respectively. In a Maxwell equation $e'=S-j_*$ with prescribed drive $S$, the same convention gives $(1-\kappa_\Lambda)e'=S-j_\Lambda$ and $(e^2/2+r_*)'=eS$. This is an algebraic identity at fixed cutoff. The finite part depends on the reference convention. The corrected matter density by itself need not be positive. This argument makes no claim of a complete renormalized theory or a positive field coefficient at arbitrarily large cutoff.

Expanding $\omega^{-5}$ about $P$ and using $\int_{-1}^1(1-\xi^2)d\xi=4/3$ and $\int_{-1}^1\xi^2(1-\xi^2)d\xi=4/15$, the order $P^{-4}$ terms vanish under angular integration. The results per logarithmic momentum interval, divided by $C$, are

$$
\begin{aligned}
P^3\int_{-1}^1 w_*d\xi
 &=P^{-2}\left(\frac{a^2e^2}{6}+\frac{e'^2}{24}-\frac{ee''}{12}\right)+O(P^{-3}),\\
P^3\int_{-1}^1 J_*d\xi
 &=P^{-2}\left(\frac{a^2e'}{3}+\frac{ae^2}{3}-\frac{e'''}{12}\right)+O(P^{-3}).
\end{aligned}
$$

The derivative of the first coefficient equals $e$ times the second. For an interval $[P,2P]$, integration multiplies the leading coefficient by $3/(8P^2)$.

## Numerical evidence from the incoming spinor

We chose $s/T=-1/2$ so both $e$ and $e'$ are nonzero. Each entry below is the contribution between the two momenta divided by $C\log 2$. “Before” already includes subtraction of the instantaneous negative level. “After” includes the additional matched subtraction.

| $T$ | Band | Energy before | Energy after | Current before | Current after |
|---:|---:|---:|---:|---:|---:|
| 3 | 256–512 | 0.10308496 | $1.690\times10^{-6}$ | 0.08076141 | $-9.775\times10^{-7}$ |
| 3 | 512–1024 | 0.10308374 | $4.224\times10^{-7}$ | 0.08076218 | $-2.444\times10^{-7}$ |
| 8 | 256–512 | 0.10309491 | $1.164\times10^{-5}$ | 0.03028302 | $-2.871\times10^{-6}$ |
| 8 | 512–1024 | 0.10308623 | $2.910\times10^{-6}$ | 0.03028519 | $-7.175\times10^{-7}$ |

We test the large-$P$ expansion against the exact incoming solution. Write $v_s=(1+\tanh(s/T))/2$, $\omega_\pm=\sqrt{\rho^2+(k\pm T)^2}$, $\delta=iT(\omega_--\omega_+)/2$ and
$F={}_2F_1(\delta-iT^2,1+\delta+iT^2;1+iT\omega_-;v_s)$.
The upper component of the negative-frequency spinor is proportional to $v_s^{iT\omega_-/2}(1-v_s)^{-iT\omega_+/2}F$. This follows by inserting it into $\psi_1''+(\omega^2+i e)\psi_1=0$. The lower component follows from $\rho\psi_2=i\psi_1'-b\psi_1$. The common phase and normalization cancel in the Bloch vector.

The [script](tail.py) compares a 12 by 20 Gauss–Legendre rule in $\log P,\xi$ with an 8 by 12 rule, using 45 and 32 decimal digits for the special functions and double precision for the nodes. The six bands start at $P=16$ and double successively. The largest difference in the four displayed quantities over all bands is below $2\times10^{-14}$. This is a numerical comparison. A direct complex spinor integration starting at $-15T$ checks three other modes at both $s/T=\pm1/2$ for both durations. The largest component difference is below $9\times10^{-12}$.

## Failure of a finite-time vacuum reset

Set $x_i=y_i=0,z_i=-1$ at finite $s_i$ with $e_i\ne0$. For fixed $s>s_i$ the difference from the smooth incoming state starts with $\Delta y_i=\rho e_i/(2\omega_i^3)+O(P^{-4})$ and $\Delta x_i=O(P^{-3})$. It rotates through $\Theta=2\int_{s_i}^s\omega\,ds$. Omitting the $d$ coupling in the difference equation changes the vector by $O(P^{-3})$ on a fixed interval, since its norm is $O(P^{-2})$. Thus with $D=s-s_i$ and $B=2\int_{s_i}^s a\,ds$,

$$
\begin{aligned}
w_{*,{\rm reset}}&=\frac{1-\xi^2}{8P^3}\left[e_i^2-2e_i e\cos(2PD+\xi B)\right]+O(P^{-4}),\\
J_{*,{\rm reset}}&=\frac{1-\xi^2}{2P^2}e_i\sin(2PD+\xi B)+O(P^{-3}).
\end{aligned}
$$

Here $\Theta=2PD+\xi B+O(P^{-1})$. The energy has a surviving $C e_i^2\log\Lambda/6$ term because the oscillatory part integrates conditionally at fixed $D>0$. In the current, the angular factor is $A(B)=4(\sin B-B\cos B)/B^3$, with $A(0)=4/3$. Whenever $A(B)\ne0$, each band $[\pi m/D,(\pi m+\pi/2)/D]$ of integer index $m$ contributes a current approaching $C e_i A(B)/(2D)$. The error integrated on this fixed-width band tends to zero. Hence the sharp-cutoff current fails the Cauchy criterion.

For $T=3$, $s_i=-1/8$, $s=1/8$, symmetry gives $B=0$. The limiting contribution divided by $C$ is **2.66204239**. An independent time integration of the moving-basis equations gives 2.66204710, 2.66204355, 2.66204268 and 2.66204246 for $m=8,16,32,64$. This is a deliberately abrupt preparation. It illustrates why initializing an instantaneous vacuum at nonzero field can affect cutoff tests even when the later pulse is smooth. These statements concern a sharp canonical cutoff and do not exclude other state preparations or summation prescriptions.

## Reproduction

With Python, NumPy, SciPy and mpmath 1.3.0 installed, run the following beside [tail.json](tail.json).

~~~sh
python -I -B tail.py
~~~
