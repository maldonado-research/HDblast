# How fast can the first two modes fill?

[Study guide](README.md) · [Two-mode check](short.py)

A contact with one moving direction can fill that direction immediately in the limit of strong pulses. Filling a second direction takes time. For two matched modes with angular frequency span $W>0$, the largest possible normalized mean at time $T>0$ is

$$
 S_{\rm sup}(T)=1+\sin^2\!\left(\min\{WT/2,\pi/2\}\right).
$$

This supremum allows a choice of the initial contact direction, two available donors and arbitrarily strong short contacts. The initial mean at $T=0$ is zero. For finite strength the expression is an upper bound.

## A bound valid for any finite number of modes

The initially empty matched modes have covariance $C$. The donor covariance starts at $fI$ with $0<f\le 1$. Passive one-particle evolution implies $0\le A=C/f\le I$ by compression of the evolved donor projector. Write $S=\operatorname{Tr}A$. Work in the frame where the free motion of the matched modes has been removed and the only donor contact is through the unit vector $u(t)$. Put

$$
 P=uu^\dagger,\quad Q=I-P,\quad X=\operatorname{Tr}(QA),\quad
 \sigma=\|Q\dot u\|,\quad \ell(T)=\int_0^T\sigma(t)\,dt.
$$

For $u(t)=e^{i\Omega t}u(0)$, $\sigma$ is the standard deviation of $\Omega$ in $u(0)$. It is at most $W/2$ by centering the spectrum at its midpoint. If there is only one mode, $S\le1$. Otherwise take $d=K-1\ge1$, the dimension orthogonal to the contact.

The contact cannot change the compression $QAQ$ with $Q$ held fixed, so $\operatorname{Tr}(Q\dot A)=0$. When $\sigma>0$ define $v=Q\dot u/\sigma$ and $y=v^\dagger A v$. Then

$$
 \dot X=-2\sigma\operatorname{Re}(v^\dagger A u),\qquad
 |v^\dagger A u|^2\le v^\dagger A^2 v-y^2\le y(1-y).
$$

At zero speed $\dot X=0$. Since $y\le X$ and $1-y\le d-X$, the speed obeys

$$
 |\dot X|\le \sigma g(X),\qquad
 g(x)=2\sqrt{z(1-z)},\qquad z=\min\{x,d-x,1/2\}.
$$

Starting at $X=0$ gives $\int_0^{X(T)} dx/g(x)\le\ell(T)$. To handle the endpoints, first replace the denominator by $\max(g,\epsilon)$, apply the chain rule and let $\epsilon$ decrease to zero. Instantaneous contacts at fixed $u$ preserve $X$. Integration and inversion give $S(T)\le1+X_{\max}(\ell(T))$ with

$$
 X_{\max}(s)=
 \begin{cases}
 \sin^2 s & 0\le s\le\pi/4,\\
 s+1/2-\pi/4 & \pi/4\le s\le d-1+\pi/4,\\
 d-\sin^2(d-1+\pi/2-s) & d-1+\pi/4\le s\le d-1+\pi/2,\\
 d & s\ge d-1+\pi/2 .
 \end{cases}
$$

In particular, the first gain above one is at most quadratic in the elapsed angle. The envelope need not be attainable for more than two modes or for a prescribed unbalanced contact.

## A two-mode construction

For $d=1$ the middle linear interval has zero length. Choose $\Omega=\operatorname{diag}(-\omega,\omega)$ with $\omega=W/2$ and $u(0)=(1,1)^\mathsf{T}/\sqrt2$. Swap one donor into the contact at $t_0=T-\min(T,\pi/(2\omega))$. Swap the other donor into the contact at $T$. In the instantaneous limit

$$
 A(T)=P(T)+Q(T)P(t_0)Q(T),\qquad
 S(T)=2-|u(T)^\dagger u(t_0)|^2=1+\sin^2(\omega(T-t_0)).
$$

The second donor replaces the component along $u(T)$, leaving the perpendicular component intact. Discarding the first donor is unnecessary.

For a finite check, use square pulses of duration $\delta<(T-t_0)/2$ starting at $t_0$ and ending at $T$, respectively. In the co-rotating frame the dimensionless pulse generator is $\delta(\Omega\oplus0)+(\pi/2)V_j$, where $V_j$ exchanges $u(0)$ with donor $j$. Dropping the free term changes each pulse unitary by at most $\omega\delta$ in operator norm by Duhamel's formula. Including the corresponding free interval on the ideal side costs at most another $\omega\delta$. The full unitary error is at most $4\omega\delta$. Compressing to two matched modes bounds the error in $S$ by $16\omega\delta$. Thus square pulses approach the bound at fixed $T>0$ as their strength grows.

Run `python3 -I -B short.py` to compare direct four-mode unitaries with the envelope. The construction assumes controllable contacts. It supplies no physical source for the donors or the pulse timing.
