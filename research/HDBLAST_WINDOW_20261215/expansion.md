# An expanding example with an initially empty daughter sector

[Overview](README.md) · [Common proof](window.md) · [Masses and phases](dispersion.md) · [Arithmetic](certify.py)

During this short interval a smaller exposure lowers the leading scale $\tau^2$. To isolate particle sharing, compare the two exact means to **the same leading production calculation with the same expansion history**. The sign difference survives, even with a time-dependent coupling. A very short exposure to the source makes the effect smaller.

## Prescribed dynamics

Use the [massive model](dispersion.md) with the same comoving momentum profiles, $m=4,8,\ldots$ and $f=1/4$. On $[0,t]$ let the scale factor $s(u)\ge1$ be continuous. In the energies replace $2\pi x$ by $2\pi x/s(u)$. Multiply the entire conversion vertex and its adjoint by a real, integrable nonnegative envelope $\lambda(u)$. Define the **exposure** $\tau=\int_0^t\lambda(u)\,du$. Assume $0<t\le0.02$ and $0<\tau\le0.02$. An example is $\lambda=s^{-3/2}$, the inverse square root of the relative physical volume. This is an assumed coupling prescription. The model keeps fixed comoving particle operators and a diagonal free Hamiltonian. It omits gravitational pair creation, changing spinor factors, mode mixing due to the geometry and backreaction.

With $w_{qk}$ and $f_q$ as in [the common proof](window.md), let

$$
 \Phi_{qk}(u)=\int_0^u\Delta_{qk}(v)\,dv,\qquad
 Q(t)=\frac1{fV}\sum_{q,k}f_q w_{qk}
 \left|\int_0^t\lambda(u)e^{i\Phi_{qk}(u)}\,du\right|^2 .
$$

Here $\Delta$ is the instantaneous energy of the two daughters minus that of their donor. Exchanging outgoing momenta interchanges the two models and preserves $\Delta$, so $Q$ is identical in B and F. It is the two-insertion term, distinct from the full isolated donor probability. The following inequalities apply in every box and in the limiting mean.

$$
 \boxed{Y_{m,B}(t)> Q(t)+0.75\,\tau^4,\qquad
 Y_{m,F}(t)< Q(t)-1.42\,\tau^4 .}
$$

## Why the distinction survives

The [mass bounds](dispersion.md) are uniform for $s\ge1$. The triangle inequality still holds and the kinetic upper bounds only decrease. The absolute Fourier sum of each residual dispersion stays below one since the squared momentum term is divided by $s^2$. Over an interval of length at most $t$, the integrated dispersion has norm at most $t$, so the phase multiplier has norm at most $e^t$. Thus the two graph estimates in [window.md](window.md) apply unchanged except for the time integrals. With $2n$ vertices the ordered integral of the product of the envelopes equals $\tau^{2n}/(2n)!$ by permutation symmetry. The combined tail for $n\ge3$ is bounded by $0.34\,\tau^4$. Fixed orders converge in volume by dominated convergence with the integrable product of envelopes.

With phases removed, the four-insertion term is the flat quartic coefficient times $\tau^4$. The real part of each connected contribution changes by at most its absolute unphased weight times $(4t)^2/2$. This uses the bound $|\Delta|\le1$ for **all** interacting modes, including donors created by an inverse reaction. Summing costs at most $(85/3)(4t)^2\tau^4/2<0.091\,\tau^4$. The coefficient floors $3083123/2592000$ and $4811123/2592000$ in magnitude give the result.

## When the simpler reference works

On initially occupied channels $|\Delta|\le1/8$. Let $U,U'$ be independent times with density $\lambda/\tau$. In each channel the loss relative to $\tau^2$ is at most $\tau^2\,\mathbb E[(U-U')^2]/128$, by $1-\cos x\le x^2/2$. Since $\operatorname{Var}U\le t^2/4$,

$$
 0\le\tau^2-Q(t)\le\tau^2 t^2/256.
$$

For example at $t=0.02$, set $s(u)=1+3u/t$ and $\lambda=s^{-3/2}$. The scale factor grows by four and direct integration gives $\tau=t/3=1/150$. Model B is then **above** $\tau^2$ by more than $0.71\tau^4$ and F is **below** it by more than $1.42\tau^4$. The separation exceeds $4.28\times10^{-9}$ pairs per mean initial donor. With an arbitrarily small $\tau/t$ the loss bound alone no longer guarantees a positive correction relative to $\tau^2$. The comparison with $Q$ avoids this problem.

A rapid prescribed expansion here tests the inequalities. No Friedmann constraint, energy budget for the source, thermal distribution or physical time in seconds is inferred.
