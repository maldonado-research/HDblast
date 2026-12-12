# What travels between the source and the shell?

The [outgoing Vaidya model](https://github.com/maldonado-research/HDblast/blob/d4de9f71170d31c68830614d1de9843baedccf23/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/finite/README.md) propagates a flux. A coherently driven oscillator also needs a sign. This distinction matters when interpreting the drive as a field.

## Exact null transport and the choice of sign

On one side let $U$ be retarded time, $s$ donor proper time and $\tau$ receiver proper time. Use the existing tension normalization for stress. In the gap

$$
ds_5^2=-f\,dU^2-2\,dU\,dr+r^2d\Omega_3^2,\qquad
f=1+r^2-\mu(U)/r^2,\qquad B_s=ds/dU,\quad B_w=d\tau/dU .
$$

Choose the sign from the donor oscillator and define $A_0(U)$ by $A_0^2=B_s^2 P(s)$, where $P$ is the luminosity of one donor. The gap equation gives $d\mu/dU=-4PB_s^2$, so the tension-normalized stress has only $T_{UU}=-(d\mu/dU)/(4r^3)=A_0^2/r^3$. For identical copies the symmetric channel at the receiver has $j=\sqrt{2}A_0/(a^{3/2} B_w)$. Then $j^2=2P(B_s/B_w)^2/a^3$. Gravity alone cannot determine the sign of $j$.

One effective bulk description uses a null potential $\sigma$ and multiplier $L$ with action density $-\sqrt{-g}\,L(\nabla\sigma)^2/2$. Variation gives $(\nabla\sigma)^2=0$ and $\nabla_a(L\nabla^a\sigma)=0$. The choice $d\sigma/dU=A_0$, $L=r^{-3}$ solves both equations since the only current component is radial and $r^3 L\nabla^r\sigma=-A_0(U)$. It gives exactly the stated stress and $j=\sqrt{2L}\,d\sigma/d\tau$ at the shell. This represents prescribed null dust in the interior of the gap. The sign convention, symmetric combining of the two inputs and conversion at the surface require additional boundary assumptions.

## A freely propagating scalar gives a different stress

For a real, minimally coupled, canonical massless radial scalar $\Phi$, $T_{rr}=(\partial_r\Phi)^2$. Exact agreement with Vaidya stress on an open gap forces $\Phi=\Phi(U)$. The wave equation then reduces to $\Box\Phi=-3\Phi_U/r=0$. Thus a nonzero pure Vaidya pulse cannot be this free scalar.

There is a useful separate comparison on a **fixed metric**. Prescribe the same outward signal at the source, set the initial field gradients to zero and impose a fully absorbing receiver. The following bound concerns the waveform up to the last direct ray. The [receiver estimate](robustness/README.md) extends this calculation through a scattered tail and tests the climb at fixed geometry. The gravitational response to a different stress tensor remains open.

Set $D=\partial_U-(f/2)\partial_r$, $A=r^{3/2}D\Phi$ and $C=r^{3/2}\partial_r\Phi$. Expanding $\Box\Phi=0$ gives

$$
\partial_r A=\frac{3f}{4r}C,\qquad DC=-\frac{3}{2r}A+\frac{f_r}{2}C.
$$

For a timelike surface with $B=d\tau_{\rm surface}/dU$, unit tangent $T$ and unit normal $N$ toward increasing radius, $T-N=2D/B$ and $T+N=B\partial_r$. Its net outward flux times $r^3$ is $(A/B)^2-(BC/2)^2$. Impose $A(U,R(U))=A_0(U)$ at the donor and $C(U,a(U))=0$ at the receiver. These are local characteristic data. The condition at the receiver sends no wave back into the gap. The boundary model assigns the mismatch energy to matter on the shell. The scalar can still scatter in the interior. The donor absorbs returning waves and continues emitting its prescribed outward amplitude. Compatibility at first light uses $A_0(0)=0$.

## Error over a short radial gap

Take the following bounds throughout the direct illumination, with $U=0$ at the first ray.

$$
4.69\le R<a\le4.70,\qquad 9\le\mu\le22.1,\qquad
4.5\le B_w\le4.9,\qquad 0\le U\le U_T\le0.002 .
$$

The [source-clock runs](live/results.json) sample $R>4.6951$, $4.6995<a<4.70$ and $4.6978<B_w<4.6998$ for both preparations. They give $(\tau_T-\tau_1)/\min B_w<0.001795$ using the sampled minimum, with decreasing $\mu$ from 22.09 to above 9.395. The following estimate assumes the wider bounds hold continuously. The trajectory checks are numerical.

Then $0<f<23.1$ and $f_r/2<5$. Write $M(U)=\sup_r |A(U,r)|$ and $K(U)=\sup_r |C(U,r)|$. A past ingoing characteristic hits either the initial ray or the receiver because the boundaries are timelike. In both cases $C$ vanishes there. Integrating first on that characteristic, then on the outgoing ray, gives

$$
K(U)\le \frac{3}{2(4.69)}\int_0^U e^{5(U-z)}M(z)\,dz,
\qquad
\sup_r |A(U,r)-A_0(U)|\le \frac{3(23.1)(0.01)}{4(4.69)}K(U).
$$

With the $L^2(dU)$ norm, the convolution bound is the integral of its positive kernel times $\|M\|_2$. Combining the inequalities defines

$$
\delta=\frac{3(23.1)(0.01)}{4(4.69)}
        \frac{3}{2(4.69)}\frac{e^{0.010}-1}{5}<2.375\times10^{-5}.
$$

Thus $\|M\|_2\le\|A_0\|_2/(1-\delta)$. At the receiver put $j_\Phi=\sqrt2 A(U,a)/(a^{3/2}B_w)$. The measure $a^3 d\tau$ on the squared drive maps to $2\,dU/B_w$ on the squared amplitude. Consequently

$$
\frac{\|j_\Phi-j\|_{L^2(a^3 d\tau)}}{\|j\|_{L^2(a^3 d\tau)}}
\le\epsilon=\sqrt{4.9/4.5}\,\frac{\delta}{1-\delta}
<2.5\times10^{-5}.
$$

The fractional change of received energy over these rays is bounded by $2\epsilon+\epsilon^2<5\times10^{-5}$. This is an integrated waveform estimate for a specified absorbing boundary, even if the input has zeros. It is independent of a high-frequency expansion. A solution of the coupled Einstein–scalar system would still need the inward characteristic, the altered source recoil and a dynamical boundary law accounting for all outgoing power.
