# A finite line that receives scalar work and can give it back

A scalar can lose energy to an initially quiet, lossless system. Before a disturbance returns, the scalar feels local drag. After the return, the force remembers the past and can supply energy to the scalar. The same construction fixes the pressure of the stored energy **once we specify how its action depends on the shell geometry**.

This note replaces the added damping and fluid of the [earlier shell calculation](../HDBLAST_AFTER_CREST_20261213/inclusion.md) with one internal degree of freedom for each point of an interval. The [work comparison](../HDBLAST_AFTER_CREST_20261213/work.md) motivates a separate channel. The direct wave force $f$ retains its own energy balance. The incoming signal, its reflection at the shell and the internal return described here are distinct.

## 1. Geometry, clocks and action

Use the normalized shell units. Let $t$ denote proper time from contact, $a_0$ the contact radius, $\alpha=a/a_0>0$, $H=\dot\alpha/\alpha$, $u=\dot\phi$. Define
$$
 s(t)=\int_0^t\frac{dt'}{\alpha(t')},\qquad
 v=\phi_s=\alpha u,\qquad
 \ell=D/2.
$$
Here $s$ measures conformal time in contact units. The archived wave clock is $\eta=\lambda s$. In this note $D>0$ is the **round-trip time in $s$** and $z>0$ is an impedance. Both are constants. The internal coordinate $x\in[0,\ell]$ has unit propagation speed in $s$. It does not label positions on the three-sphere.

Per unit physical volume at contact, postulate
$$
 S_X=\frac z2\int ds\int_0^\ell (X_s^2-X_x^2)\,dx,\qquad X(s,0)=\phi(s).
$$
The far end is either free, $X_x(s,\ell)=0$ with displacement reflection coefficient $R=+1$, or fixed, $X(s,\ell)=0$ with $R=-1$. Take $X=X_s=0$ initially and $\phi(0)=u(0)=0$. There is no incoming excitation prepared in the line.

To obtain the homogeneous stress, choose an arbitrary time coordinate $y$ with positive lapse $N$, so $dt=N\,dy$. Holding the reference volume, line parameters and fields at fixed $y,x$ when varying the metric gives
$$
 S_X=\frac z2\int dy\int_0^\ell
 \left(\frac{\alpha}{N}X_y^2-\frac{N}{\alpha}X_x^2\right)dx,\qquad
 E=\frac z2\int_0^\ell (X_s^2+X_x^2)\,dx .
$$
With $X_s=\alpha X_y/N$ the variations are
$$
 \frac{\delta S_X}{\delta N}=-\frac E\alpha=-\alpha^3 r,\qquad
 \frac{\delta S_X}{\delta\alpha}=\frac{NE}{\alpha^2}=3N\alpha^2 p .
$$
The last equalities define energy density and isotropic pressure in a homogeneous volume proportional to $\alpha^3$. Therefore
$$
 \boxed{r=E/\alpha^4,\qquad p=r/3.}
$$
The proper energy per unit contact volume is $\alpha^3 r=E/\alpha$. The quantity $E$ is the conformal energy. The pressure follows from the two metric factors in the action. This variation probes the homogeneous stress only. An action for spatial perturbations or a covariant completion would require additional physics. A different scaling of the internal length, tension or endpoint terms under metric variation can change this result.

## 2. Force, work and conservation

Varying $X$ gives $X_{ss}=X_{xx}$. The far-end term vanishes for either boundary condition. The contact term is $+z\int X_x(s,0)\,\delta\phi\,ds$. Combine it with the scalar action $\int dt\,\alpha^3(u^2/2-V)$, allowing the same external and wave forces as before. Define the force **on the line** in conformal units by $P=-zX_x(s,0)$. Then
$$
 h=P/\alpha^4,\qquad
 \dot u=2b_s j-(3H+b_s^2)u-V_\phi-f-h .
$$
Here $b_s$ retains its meaning as the earlier incident coupling. There is no additional constant damping term. Integration by parts in $x$ gives
$$
 E_s=z[X_s X_x]_0^\ell=Pv,\qquad
 \frac{dE}{dt}=\alpha^4 h u,\qquad
 \dot r+4Hr=h u .
$$
Thus the term $-hu$ in scalar energy is exactly canceled by the gain in line energy after accounting for its dilution. The line contributes $4r$ to the shell enthalpy combination $3(\rho+p)$ and zero to the trace $\rho-3p$. Counting both $r$ and a second fluid fed by the same work would violate the balance.

## 3. Retarded solution and the signs of the echoes

Let $B(s)=0$ for $s\le0$ and write $A=B_s$. The outgoing and returning parts are
$$
 X(s,x)=B(s-x)+R B(s+x-D).
$$
The spatial derivatives at $x=\ell$ cancel for $R=+1$, while the values cancel for $R=-1$. The driven end gives
$$
 v(s)=A(s)+R A(s-D),\qquad P(s)=z[A(s)-R A(s-D)] .
$$
Extend $v$ by zero before contact. Recursion for $A$ now gives
$$
 \boxed{h(t)=\frac{z}{\alpha(t)^4}
 \left[v(s)+2\sum_{k\ge1}(-R)^k v(s-kD)\right],\qquad s=s(t).}
$$
Only finitely many terms enter at finite $s$. The first force echo has sign $-R$ relative to the delayed velocity. The sign comes from the spatial derivative at the driven end and the readjustment of its outgoing wave. The retarded proper time $t_k$ solves $\int_{t_k}^{t}dt'/\alpha(t')=kD$.

Before $s=D$ both terminations give
$$
 h=z\alpha^{-3}u,\qquad \dot r+4Hr=z\alpha^{-3}u^2.
$$
Even this early law has a time-dependent proper damping coefficient if the radius changes. Treating the line as semi-infinite gives that law for every finite time. Suppressing all returns in a finite-line calculation is equivalent at the driven end to this open continuation. Energy carried past a finite absorbing end must still be tracked if it is to gravitate with the shell.

For the reflecting line the energy simplifies to
$$
 \boxed{E(s)=z\int_{s-D}^s A(q)^2\,dq\ge0.}
$$
The two cross terms cancel in $X_s^2+X_x^2$. The two squared terms cover adjacent intervals of length $\ell$. Differentiating gives $z[A(s)^2-A(s-D)^2]=Pv$, independently checking the force. In particular, net work from the quiet initial state is nonnegative. The instantaneous power can have either sign.

For an exact return test prescribe any smooth $A$ supported inside $(0,d)$ with $d<D$, and drive with $v(s)=A(s)+R A(s-D)$. The first pulse transfers $z\int A^2 ds$ to the line. The second extracts precisely that amount. At $s=D+d$ the line has zero energy. Its final displacement is uniform for the free end and zero for the fixed end. This test prescribes a boundary trajectory. A dynamical scalar need not execute it.

The formulas require only past values. With continuous, piecewise smooth $v$ and $v(0)=0$, the propagated waves have continuous first derivatives and the work law holds across joins in integrated form. For square-integrable velocity on compact intervals the finite delay sums and the energy identity still hold almost everywhere by translation and approximation. A nonquiet initial state would add an independent returning wave. For a coupled calculation with positive radius one can step forward in intervals of $s$ of length $D$, evaluating delayed quantities from the completed history.

## 4. The equivalent oscillator tower

The normal modes with **homogeneous** driven-end displacement are
$$
 e_n(x)=\sqrt{2/\ell}\sin(k_n x),\qquad
 k_n=\begin{cases}
 (n+1/2)\pi/\ell,& R=+1,\ n=0,1,\ldots,\\
 n\pi/\ell,& R=-1,\ n=1,2,\ldots .
 \end{cases}
$$
Separate the static profile by writing $X=g_R(x)\phi+Y$, where $g_+=1$, $g_-=1-x/\ell$. The remainder $Y$ has homogeneous boundary data. Define
$$
 \beta_R=\int_0^\ell (g_R')^2 dx=\frac{1-R}{2\ell},\qquad
 b_n=\int_0^\ell e_n g_R\,dx=\frac{\sqrt{2/\ell}}{k_n},\qquad
 Q_n=\int_0^\ell e_n X\,dx .
$$
The coefficients of $Y$ are $Q_n-b_n\phi$. The gradient cross term vanishes since $g_R''=0$ and the endpoint terms vanish. Parseval's identity for $X_s$ and the gradient norm of $Y$ gives
$$
 \begin{aligned}
 S_X&=\frac z2\int ds\left\{
 \sum_n[(Q_n')^2-k_n^2(Q_n-b_n\phi)^2]-\beta_R\phi^2\right\},\\
 E&=\frac z2\left\{
 \sum_n[(Q_n')^2+k_n^2(Q_n-b_n\phi)^2]+\beta_R\phi^2\right\}.
 \end{aligned}
$$
Primes on the oscillators denote $s$ derivatives. Keeping the shifted squares intact matters. The separate coefficient $\sum k_n^2 b_n^2$ diverges. Keeping finitely many terms in the shifted action gives a nonnegative energy and a finite oscillator model. This prescription differs from truncating $Y$ in the original field. The latter leaves the kinetic term $(z/2)v^2\sum_{\rm omitted}b_n^2$ in the Lagrangian.

The driven equations and quiet initial data give
$$
 Q_n''+k_n^2(Q_n-b_n\phi)=0,\qquad
 Q_n-b_n\phi=-b_n\int_0^s\cos[k_n(s-q)]v(q)\,dq .
$$
At the boundary $Y_x(s,0)=\sum k_n^2 b_n(Q_n-b_n\phi)$. Hence
$$
 P=z\left[\beta_R\phi+\frac2\ell
 \sum_n\int_0^s\cos[k_n(s-q)]v(q)\,dq\right].
$$
For instance, if $v(0)=0$ and $v$ is continuous with piecewise smooth derivative of bounded variation, two integrations by parts give $O(k_n^{-2})$ for each convolution, uniformly on a compact history. This justifies the boundary derivative series there. For rougher signals the response can be defined by the retarded formula or in the weak sense. The bare cosine series is a distribution. A finite sum does not reproduce a perfectly sharp delayed pulse.

The Laplace transform with $\operatorname{Re}\sigma>0$ gives the same impedance $\widehat P=Z_R\widehat v$ in two forms,
$$
 \begin{aligned}
 Z_R(\sigma)
 &=z\left[\frac{\beta_R}{\sigma}
 +\frac2\ell\sum_n\frac{\sigma}{\sigma^2+k_n^2}\right]\\
 &=z\frac{1-R e^{-D\sigma}}{1+R e^{-D\sigma}}
 =\begin{cases}
 z\tanh(\ell\sigma),&R=+1,\\
 z\coth(\ell\sigma),&R=-1 .
 \end{cases}
 \end{aligned}
$$
One can use a smooth continuation with compact support for the input velocity beyond the interval of interest. The first expression follows from the tower and the second from the echoes. Expanding the geometric series gives the same factors of two and alternating signs as the traveling waves. A further sign check follows from setting $q=R e^{-D\sigma}$. For $\operatorname{Re}\sigma>0$,
$$
 \operatorname{Re}Z_R=z\frac{1-|q|^2}{|1+q|^2}>0 .
$$
On the imaginary axis the response is purely reactive away from poles, consistent with a lossless finite line.

### Which zero mode?

* **Fixed far end.** The constant spatial component of the strain is $-\phi/\ell$. Its energy is $z\phi^2/(2\ell)$ and its force is $z\phi/\ell$. This is the zero-frequency term $z/(\ell\sigma)$ in the velocity impedance. Equivalently it is the constant term in the cosine memory kernel. The homogeneous displacement modes all have nonzero frequency. The static stiffness is $z/\ell=2z/D$.
* **Free far end.** The static displacement can be uniform with no strain, so the stiffness vanishes. At low frequency $Z_+(\sigma)\sim z\ell\sigma$. When force is prescribed instead of displacement, there is a free translation mode. Indeed the spatial mean obeys $z\ell\,\overline X_{ss}=P$. Its zero-frequency pole appears in the inverse response $1/Z_+$. The distinction between force drive and displacement drive avoids adding a spurious spring to the free line.

Static stiffness refers to the energy-minimizing profile at fixed endpoint position. Lossless evolution need not settle to that profile.

## 5. Optional compliant contact

One can soften the ideal contact by letting $Y_0=X(s,0)$ move independently and adding the spring action
$$
 S_{\rm c}=-\frac\kappa2\int(\phi-Y_0)^2\,ds,\qquad \kappa>0.
$$
With $w=(Y_0)_s$ the boundary equations are
$$
 P=\kappa(\phi-Y_0)=-zX_x(s,0),\qquad P_s=\kappa(v-w).
$$
The line is driven by $w$ in place of $v$. Add $P^2/(2\kappa)$ to the line energy. Its derivative is $P(v-w)$, giving total power $Pv$. The spring carries the same pressure-to-density ratio by the lapse and volume variation of its conformal action.

The impedance becomes $Z_R/(1+\sigma Z_R/\kappa)$. The free static stiffness is still zero. The fixed static stiffness becomes $(1/\kappa+\ell/z)^{-1}$. Before any return, $P=zw$ and with $\tau=z/\kappa$ we obtain
$$
 \tau P_s+P=zv,\qquad
 P(s)=\kappa\int_0^s e^{-(s-q)/\tau} v(q)\,dq .
$$
For $v(0)=0$ the difference $|P-zv|$ at prescribed velocity is at most $z\tau\sup_{[0,s]}|v_s|$ for Lipschitz $v$, using the essential supremum. In proper time the early equation is $\tau\alpha(\dot h+4Hh)+h=z\alpha^{-3}u$. Once a disturbance returns, the exponential alone no longer describes the force. With $A$ the outgoing wave derivative of the softened contact, zero before contact, the exact continuation is
$$
 \tau P_s+P=z[v(s)-2R A(s-D)],\qquad
 A(s)=P(s)/z+R A(s-D).
$$
The spring changes the coupling at high frequencies while retaining infinitely many internal modes. A finite mode truncation is a different change of model.

## What this construction establishes

The action supplies a causal storage mechanism with a calculable force, nonnegative energy and radiation-like homogeneous pressure. Its length, impedance, metric scaling and initial state remain physical assumptions. No scattering or equilibration process has been included. Stored energy gives no temperature or entropy prediction. An internal coordinate and a tower of oscillator variables give the same boundary response, so that response by itself cannot identify an extra spatial dimension or the origin of the incident signal. The shell and its incoming data are already present at contact. Any claim about a turn or subsequent expansion requires solving the changed dynamics.
