# The donor clock after recoil

What is the probability of finding an excitation on either donor after the source passes? At each incident energy, the passing particle leaves with a different kinetic energy for each internal energy. Tracing out its motion changes the weight of the slow decay. For the fixed packet below the inverse-cube time scale survives.

Let $P_D^{\rm phys}(t)$ denote the probability on the two donors per incident particle in the interacting scattering solution. Let $P_D^{\rm out}(t)$ be the same projection on the freely evolved outgoing asymptote. Write $P_D(t)$ for either probability, suppressing the dependence on the donor half-splitting $h$. For every fixed $T>0$ we obtain

$$
 \lim_{h\downarrow0} P_D(T/h^3)
 =\frac{K_0(0)}{A^2} e^{-2\gamma T}
 \simeq 0.225903\, e^{-93.8081 T}.
$$

The two probabilities can differ substantially during the encounter. At the packet center time $t=0$, the physical value is exactly half the outgoing one.

## The translated packet

Use the [vacuum and contact model](scattering.md) with $\Omega=1$, $\lambda=2$, internal Hamiltonian $H_h$ from the [threshold analysis](threshold.md) and $0\le h\le0.0025$. The incident source comes from the left. Take $f=|I|^{-1/2}\mathbf1_I$ on $I=[2.24,2.26]$ in energy normalization, with equal phases at the origin at time zero. Write $\Pi_h(de)$ for the spectral resolution of $H_h$ and set

$$
 \rho_h(de)=\langle D_-,\Pi_h(de)D_-\rangle,\qquad
 \nu_{j,h}(de)=\langle D_j,\Pi_h(de)D_-\rangle,\quad j\in\{+,-\}.
$$

The labels here denote donor parity. In particular $\nu_{-,h}=\rho_h$. With $t_h(E)$ the real positive vacuum transmission amplitude, put

$$
 b_h(E)=-i E^{-1/4}t_h(E) f(E)\quad(E\in I),
 \qquad b_h(E)=0\quad(E\notin I).
$$

For source kinetic energy $s>0$ define a vector in $L^2(ds)$ and its squared norm by

$$
 U_h(e)(s)=\sqrt2\,s^{-1/4} b_h(s+\Omega+e),\qquad
 K_h(e)=\|U_h(e)\|^2=
 2\int_I \frac{|b_h(E)|^2}{\sqrt{E-\Omega-e}}\,dE .
$$

The factor $\sqrt2$ combines the two equal outgoing branches for the purpose of tracing over them. In fact the excited Fourier amplitude for each signed momentum $p$ is $\sqrt2\,b_h(p^2+\Omega+e)$. Each sign contributes the Jacobian $|dp|=ds/(2\sqrt{s})$. The phases $e^{-it(s+\Omega)}$ cancel in the trace. Thus the exact answers for the outgoing state are

$$
 \begin{aligned}
 P_{\rm ex}(h)&=\int K_h(e)\,\rho_h(de),\\
 P_D^{\rm out}(t)&=\sum_{j=\pm}
  \left\|\int e^{-ite}U_h(e)\,\nu_{j,h}(de)\right\|^2 .
 \end{aligned}
 \tag{1}
$$

The first is the total excitation probability. Dividing the second by the first conditions the outgoing state on excitation. Selecting one outgoing direction halves both probabilities.

Equation (1) keeps coherence at the **same outgoing source momentum**. Two internal energies $e,e'$ enter through $\langle U_h(e'),U_h(e)\rangle$, which vanishes for $|e-e'|\ge0.02$ because the translated packets do not overlap. In particular the negative pole at $-y<-0.047$ for $h>0$ has no cross term with the continuum at any time in (1). Internal energies closer together can interfere. The energy-resolved outgoing probabilities alone do not specify this observable.

## During the encounter

Let $R_t(x)$ be the full-line right-moving excited packet of the outgoing asymptote. The left-moving packet is $R_t(-x)$. The exact excited part of the interacting solution at $x$ is $R_t(|x|)$ by contact matching. Projecting onto the donors preserves the orthogonality of the two momentum signs on the whole line. Therefore

$$
 P_D^{\rm out}(t)-P_D^{\rm phys}(t)=
 2\int_{x<0}\|P_D R_t(x)\|^2\,dx\ \ge0 .
 \tag{2}
$$

For the specified real incident amplitude the excited coefficient has common phase $-i$ and the internal operator is real. Conjugation gives $R_{-t}(-x)=-\overline{R_t(x)}$. Hence $P_D^{\rm phys}(t)+P_D^{\rm phys}(-t)=P_D^{\rm out}(t)$, proving the center-time assertion.

For $t\ge1$ the right side of (2) is $O(1/t)$ uniformly in $h$. At fixed $e$ and $x<0$ the phase $\sqrt{E-\Omega-e}\,x-Et$ has energy derivative of magnitude at least $c(t+|x|)$ for some $c>0$. The energy amplitudes and their interior derivatives are uniformly bounded on $I$, since all channels have a common positive kinetic margin. Integrating once by parts including the two endpoint terms gives a bound $C/(t+|x|)$. Squaring and integrating in $\rho_h$ and $x$ proves the claim. The same reasoning applies to the full excitation probability. This uniform estimate permits a time depending on $h$ in the scattering limit.

### A finite-time bound

The internal spectral support lies in $[-0.25,0.96]$ since $H_h\ge-gI$, $g=\sqrt{0.06}$, and there is no upper eigenvalue. Thus $U_h(e)$ is supported on $J_s=[0.28,1.51]$. Test each vector in (1) against $s^{1/4}\mathbf1_{J_s}$ and use Cauchy–Schwarz. Translation in $s$ removes the dependence on $e$ in that test, giving

$$
 P_D^{\rm out}(t)\ge
 \frac{2|\int_I b_h(E)\,dE|^2}{\int_{J_s}\sqrt{s}\,ds}\,
 S_h(t)\ \ge\ 0.0045\,S_h(t),\qquad
 S_h(t)=\|P_D e^{-itH_h}D_-\|^2 .
$$

The prefactor exceeds $0.0045$ since $t_h(E)\ge[1+(2.24\times0.28)^{-1/2}]^{-1}>0.44$ and $b_h$ has constant phase. At $h=0.00125$ this gives $P_D^{\rm out}(t)>0.000427$ for $0\le t\le100$ by the [internal bound](threshold.md). At the center $P_D^{\rm phys}(0)>0.00225$ follows from $S_h(0)=1$ and (2). The bound over the whole interval applies to the outgoing asymptote only.

## The order of the limits

At fixed $h$, let $e_b$ be the accessible internal eigenvalue. It is zero at matching and $-y$ otherwise. The continuous part of (1) decays by the Riemann–Lebesgue lemma, also valid for integrable Hilbert-space-valued densities by approximation with simple functions. The bound component gives

$$
 P_D^{\rm phys}(\infty)=P_D^{\rm out}(\infty)=K_h(e_b)\,S_h(\infty).
$$

At $h=0.00125$ the [packet brackets](capture.csv) put this probability between $0.0000590522064145$ and $0.0000590522064147$. More generally $S_h(\infty)=O(h^2)$ for positive $h$ approaching zero. At zero splitting the odd level carries spectral mass $1/A$ and has donor probability $1/A$.

At fixed finite time the excited packet depends continuously in norm on $h$ at zero. Indeed $H_h\to H_0$ in norm and $t_h(E)\to t_0(E)$ uniformly by continuous functional calculus with the common kinetic margin. The map $e\mapsto U_0(e)$ is continuous in $L^2(ds)$ by continuity of translation, and $U_h\to U_0$ uniformly there on the spectral interval. To apply functional calculus to the packet, approximate $e\mapsto e^{-ite}U_0(e)$ uniformly by finite sums of continuous scalar functions times fixed source vectors. The squared approximation error on $D_-$ is bounded by the uniform error squared by spectral integration. This proves continuity on each free branch, hence also after the half-line restriction in (2).

Consequently for either observable,

$$
 \lim_{h\downarrow0}\lim_{t\to\infty}P_D(t)=0,\qquad
 \lim_{t\to\infty}\lim_{h\downarrow0}P_D(t)=K_0(0)/A^2 .
$$

## The moving resonance

The [internal calculation](threshold.md) gives $A\simeq1.3949$, $\alpha\simeq5.55322$, $\gamma\simeq46.9041$. As $h\downarrow0$ the continuous odd density is, in $L^1(de)$ on the real line,

$$
 f_0^{\rm ac}(e)+h^{-3}L((e-\alpha h^2)/h^3)+o(1),\qquad
 L(x)=\frac{\gamma}{\pi A(x^2+\gamma^2)}.
$$

Here $f_0^{\rm ac}$ is the continuous odd density at matching. The negative atom has odd mass tending to zero. The mixed measure $\nu_{+,h}$ tends to zero in total variation. On a small closed interval around zero use spectral Cauchy–Schwarz, weak convergence from $H_h\to H_0$, and the vanishing limiting even mass as the interval shrinks. At the upper edge and in the exterior away from zero use the odd mass instead. On compact interior intervals the mixed density tends uniformly to zero by the donor resolvent formula.

The profiles $U_h$ are uniformly bounded, so all these small terms remain small in (1). The background times $U_0(e)$ decays under Fourier transformation, and replacing $U_h$ by $U_0$ costs $o(1)$. On the moving peak use $e=\alpha h^2+h^3x$. The profile tends to $U_0(0)$ for each fixed $x$ even with the sharp packet edges. Extend it by zero outside the spectral interval and apply dominated convergence against $L$. At $t=T/h^3$ the odd vector in (1) is therefore

$$
 U_0(0)\, A^{-1} e^{-i\alpha T/h}e^{-\gamma T}+o(1)
 \quad\text{in }L^2(ds).
$$

Taking the squared norm and applying (2) proves the stated result. The [packet rows at matching](capture.csv) give $K_0(0)/A^2\simeq0.225903$ and $P_{\rm ex}(0)\simeq0.477058$. Their ratio gives the conditional outgoing prefactor $0.473534$ to six decimal places. These estimates use the fixed uniform incident packet. The limit requires $T>0$. A family of incident packets narrowing with $h$ would require a new overlap analysis. The argument supplies neither a decay law at arbitrary times for fixed $h$ nor a thermalization criterion.
