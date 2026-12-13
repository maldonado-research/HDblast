# Preparing a single oscillation without changing the equations

**The same electric equation that admits a runaway also admits an exactly bounded, self-consistently prepared oscillation.** Holding the equation fixed and changing the initial spinors isolates the role of preparation. The instability of the forced response remains.

Use the [electric first variation](electric.md), with constant mass $\mu$, positive wave frequency $c\le5.65\times10^{-9}$, magnetic seed $x_0\ne0$, $y(0)=0$ and no subsequent drive $f$. Work in conformal time $\eta$. Denote $d=y'$, $x'=cy$, $\omega=\sqrt{r^2+\mu^2}$, $\Omega=2\omega$, $\kappa=q^2/(2\pi^2)$, $a=\kappa/3$, $q=.303$, $Z=a\log K$ and
$$
 W(r)=\frac{\kappa r^2}{2\omega^3}
              \left(1-\frac{r^2}{3\omega^2}\right).
$$
The fixed reference momentum is one. This note takes $.28611<\mu<.28612$, $K\ge10^6$. Infinite-radius expressions are subtracted before taking limits.

## 1. The low frequency

Define
$$
 P_K(u)=1-Z+\int_0^K W\frac{\Omega^2}{\Omega^2-u}\,dr ,
 \qquad 0\le u\le c^2 .
$$
There is a unique $u_K=\nu_K^2$ in $(0,c^2)$ such that $u_K P_K(u_K)=c^2$. This is the isolated zero $D_K(-u_K)=0$ below the two-particle continuum. Put $\chi_K=P_K(u_K)-1$. The following bounds also hold for the limiting root,
$$
 .0016<\chi_K<.0019,\qquad
 0\le u_\infty-u_K\le .001\, c^2/K^2 .
$$

For the proof, set $x=K/\sqrt{K^2+\mu^2}$. Direct integration gives
$$
 P_K(0)-1=a[\operatorname{asinh}(K/\mu)-x+x^3/6-\log K] .
$$
Its limit is $a(\log(2/\mu)-5/6)$. For $r\ge K$, write $t=\mu^2/r^2$. The ratio of the radial integrand in $P_K(u)$ to $a/r$ is
$$
 \frac{1+3t/2}{(1+t)^{5/2}}\frac{1}{1-u/(4\omega^2)} .
$$
It lies between $1-5t/2$ and one. The lower bound follows from convexity. For the upper bound use $u\le\mu^2$ and $(1+t)^{5/2}(1-u/(4\omega^2))\ge (1+t)^{3/2}(1+3t/4)\ge 1+3t/2$. Thus $0\le P_K(u)-P_\infty(u)\le5a\mu^2/(4K^2)$. Moreover
$$
 0\le P_K(u)-P_K(0)
   \le\frac{\kappa c^2}{6}\int_0^\infty\frac{r^2}{\omega^5}\,dr
   =\frac{\kappa c^2}{18\mu^2},
$$
using $4\omega^2-u\ge3\omega^2$. The [checker](modes.py) encloses the constants. Now $P_K>1$ is increasing and $uP_K(u)$ has slope greater than one. This gives existence, uniqueness and the stated root estimate.

## 2. Exact cancellation in the unforced problem

For one electric component take a multiple $\varphi(r)$ of the second derivative correction to the initial graph. With the normalization of [the previous preparation](../HDBLAST_INITIAL_STATE_20261213/contact.md) its electric term is $P_0\Gamma(P_{\rm wave}d_0)N_0\,\varphi(r)/(8\omega^3)$ in the first variation. The old choice was zero below $R=10^6$ and one above. Instead take
$$
 \boxed{\varphi_K(r)=\frac{\Omega^2}{\Omega^2-u_K}}\qquad(0\le r\le K).
$$
It differs from one by less than $1.1\times10^{-16}$. **The important change is filling the correction below $R$.** For two orthonormal wave profiles use the corresponding multiplier separately on each modal derivative before projecting to the site. At high momentum this changes the original slope by $O(r^{-5})$. The ultraviolet expansion through second order is preserved.

Let $p_r$ denote the radial contribution to the linear current divided by $W$. The driven oscillator form of the electric kernel is
$$
 p_r''+\Omega^2p_r=\Omega^2 d,\qquad
 p_r(0)=\varphi_K(r)d_0,\qquad p_r'(0)=0,\qquad
 (1-Z)d+\int_0^K W p_r\,dr=-cx .
$$
Set
$$
 d_0=-\frac{u_K}{c}x_0,\qquad
 d=d_0\cos(\nu_K\eta),\qquad
 y=\frac{d_0}{\nu_K}\sin(\nu_K\eta),\qquad
 x=x_0\cos(\nu_K\eta),\qquad p_r=\varphi_K d .
$$
These expressions solve every equation, including the constraint at contact. In the limiting equation use $P_\infty$ to combine the two terms on the left. For $K$ exactly at $Z=1$ they still solve the undivided equations. This special solution does not make general initial data compatible there.

Equivalently, in squared Laplace variable $z=s^2$ the numerator for the normalized acceleration obeys the exact identity
$$
 1-Z+\int_0^K W\varphi_K\frac{\Omega^2}{z+\Omega^2}\,dr
       =\frac{z}{z+u_K}D_K(z).
$$
It follows by partial fractions and $u_KP_K(u_K)=c^2$. The factor $D_K$ cancels for **this state and this drive**. The normalized transform is $s/(s^2+u_K)$. The time-domain construction avoids division by any zero.

At fixed $x_0$, the finite and limiting accelerations satisfy
$$
 \frac{|d_K(\eta)-d_\infty(\eta)|}{c|x_0|}
 \le \frac{.001}{K^2}\left(1+\frac12 c^2\eta^2\right).
$$
This follows by differentiating $u\cos(\sqrt u\,\eta)$ with respect to $u$. The subtracted current is $\widetilde{\mathcal J}=\chi_K d$, so over any interval starting at contact its work is exactly $\chi_K y^2/2$. This is reversible storage. It vanishes whenever $y$ returns to zero.

## 3. Why a different initial state cannot stabilize every later drive

A further force $f$ that is zero around contact leaves the initial state unchanged. Its incremental transform is $\widehat f(s)/D_K(s^2)$. At $K>K_*$ or in the formal limiting equation the pole at $s=\sigma_K$ therefore survives whenever $\widehat f(\sigma_K)\ne0$. For a nonnegative smooth pulse of compact support away from zero with positive integral the transform is strictly positive there. This excludes a bounded causal response, since the Laplace transform of a bounded function is analytic throughout $\operatorname{Re}s>0$. No adjustment made only at contact can cancel the different pole residues of all such future drives. This mathematical obstruction lies far outside the finite physical calculations. See [the time-domain estimate](continuum.md).

The [contact check](match.md) treats the corresponding graph in the nonlinear shell. Time-dependent mass, scalar driving, nonlinear occupation and spatial transport are outside the pure oscillation argument.
