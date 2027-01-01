# A single interface for the incident pulse and the escaping heat

[Results](scan.csv) · [Evolution](scan.py) · [Thermal calculation](screen.py) · [Late bound](bound.md) · [Length checks](ruler.md)

An ideal [biased junction](../HDBLAST_COUPLING_20270101/junction.md) can direct the field's reflection into the shell bath. It also lets waves from that bath escape. A filter upstream of the junction must act on **both** the incoming pulse and the outgoing heat. Here an inertial layer and one spring provide a smooth response. The lag at the mechanical endpoint is a different spring. No switch detects the end of the pulse.

## Stationary scattering

Use the earlier junction orientation, neglect line travel times, and let the filter connect one bulk combination to a matched line of unit impedance. Other bulk combinations are decoupled. Work per proper area, in the [normalization of the two faces](../HDBLAST_RESERVOIR_20270101/feedback.md). The bulk mode is a massless scalar with wall frequency $\omega$ and normal momentum $q$. Its normal derivative divided by its time derivative has magnitude $a=q/\omega$ on a travelling wave. The flux is thus $a$ times the squared velocity amplitude. Take $0<a\le1$ and use flux amplitudes throughout.

Let $p$ be the layer velocity and $f$ the series spring force. Choose equal dimensionless inertia and compliance $d>0$, with no tangential gradients in their dynamics. The bulk incident signal is $l$ and the incoming wave on the matched line is $n$ from the dump. Velocity continuity fixes the reflected bulk amplitude at $\sqrt a\,p-l$. The matched line has endpoint velocity $f+2n$, so its outgoing amplitude is $f+n$. The layer feels the difference between the bulk traction and the spring force. At normal incidence ($a=1$) the equations and power balance are

$$
 d\dot p=2\sqrt a\,l-a p-f,\qquad d\dot f=p-f-2n,\qquad
 \frac{d}{dt}\frac{d(p^2+f^2)}{2}
 =l^2+n^2-(\sqrt a\,p-l)^2-(f+n)^2.
$$

For oblique incidence use these relations only in a frequency block of a stationary patch. At fixed tangential momentum $a$ varies with frequency. The full oblique time response would have memory. With $x=d\omega$ and convention $e^{-i\omega t}$ the linear problem becomes

$$
 \begin{pmatrix}a-ix&1\\-1&1-ix\end{pmatrix}
 \binom{p}{f}=\binom{2\sqrt a\,l}{-2n}.
$$

The cross amplitude is $2\sqrt a/[1+a-x^2-i(1+a)x]$ in either direction, so the power transmission is

$$
 \mathcal A(a,x)=\frac{4a}{(1+a-x^2)^2+(1+a)^2x^2}.
$$

At normal incidence this is $4/(4+x^4)$. At high frequency the power falls as the inverse fourth power. Positive inertia, positive stiffness and the flux identity ensure passivity of the filter. The separate fixed bias in the junction breaks reciprocity. We assume it is maintained without additional work or stress. We have no material implementation in this model.

## Two different inputs

1. **Coherent input.** Set $a=1$, $n=0$. The matched output $f$ drives the mechanical endpoint through the circulator. The reflected mechanical power goes into the dump, which thermalizes it immediately. A second drag $\Gamma$ heats the same radiation.
2. **Mean thermal input.** Apply the stationary law locally at temperature $\Theta=TL$. Dump fluctuations incident on the filter escape with probability $\mathcal A$. Treat the reflected part as ultimately rethermalized on the shell with negligible delay. Include the escaped power and its normal stress. We neglect changes of thermal energy stored in the layer, noise in the field trajectory and correlations with the incident pulse. Reflected fluctuations can drive the nonlinear field. Small external leakage alone places no small bound on this internal forcing.

Use the [one-channel thermal measure](../HDBLAST_RETURNS_20270101/opacity.md) over $u=\omega/\Theta>0$, $0<a<1$,

$$
 d\mu=\frac{u^4\,du}{24\zeta(5)(e^u-1)}3a\sqrt{1-a^2}\,da,\quad
 (J,P)=4\beta\Theta r\int (1,a)\mathcal A(a,d\Theta u)\,d\mu .
$$

Here $J$ is power and $P$ is the thermal normal pressure. Use $g=106.75$, $\beta=15\zeta(5)/(\pi^5g)$, $\Theta^4=180\ell^2 r/(\pi^2 g)$ and $\ell=4244281.461733577$. Set $J=P=0$ at zero temperature. For $d=.035$ the power fraction relative to a fully open channel is about $6.34\times10^{-6}$ at $\Theta=400$ and $5.60\times10^{-4}$ at $\Theta=112$. Cooling makes the filter more transparent to the thermal spectrum. The bounds below end at a finite cut.

## Expanding shell

Use the [pulse and initial conditions](drive.md) with $R=2e^N$ and $z=1/R$. The symbols $d,e,a$ in that source formula are local to it. The filter time $d$ here is fixed throughout a run. The additional states $p,f,F$ start at zero. Assume the local stationary law for the normal signal with Hubble friction on the inertial layer, and potential pressure for both springs. Put $\tau=.00343$, $\Gamma=.05$ and $V=.039\tanh^2(\phi/.03)$. For mechanical force $F$ and field speed $v$,

$$
 \begin{aligned}
 d\dot p&=2l-p-f-3Hdp,& d\dot f&=p-f,\\
 \tau\dot F&=2\sqrt\gamma f-\gamma v-F,&
 \dot\phi&=v,\qquad\dot v=F-(3H+\Gamma)v-V'(\phi),\\
 I&=l^2,\quad O=(p-l)^2,& Q&=(f-F/\sqrt\gamma)^2+\Gamma v^2,\qquad
 \dot r+4Hr=Q-J .
 \end{aligned}
$$

Write $M=d(p^2+f^2)/2$, $e=M+v^2/2+V+\tau F^2/(2\gamma)$, $\rho=e+r$, $S=1+\rho$ and $K_{\rm kin}=v^2+dp^2$. Multiplying each velocity or force equation by its energy conjugate yields

$$
 \dot M=I-O-f^2-3Hdp^2,\qquad
 \dot\rho=I-O-J-H(3K_{\rm kin}+4r).
$$

For example, the mechanical spring contributes $2fF/\sqrt\gamma-Fv-F^2/\gamma$. The work $Fv$ cancels and the remainder combines with $-f^2$ to give the negative dump power. Now use the [wall constraint and gravity equations](../HDBLAST_RESERVOIR_20270101/feedback.md) with radial coherent pressure $I+O$ and total outward power $O+J-I$,

$$
 \begin{aligned}
 E&=H^2+z^2=\rho(2+\rho)+U,\\
 \dot H&=z^2-2U-S(3K_{\rm kin}+4r)-I-O-P,\\
 \dot U+4HU&=2S(O+J-I)-2H(I+O+P).
 \end{aligned}
$$

Differentiating the constraint recovers the same $\dot H$ for $H>0$. The auxiliary source mass prescribes local illumination. It cannot also give the total bulk term $U$ when there is outward power. Because $\dot m_{\rm src}z^4=-2(S+H)I$, the difference $\Delta U=U-m_{\rm src}z^4$ obeys

$$
 (\partial_t+4H)\Delta U=2(S-H)O+2(SJ-HP).
$$

## How the calculation was checked

The simulations omit later encounters with escaped waves throughout. Stop on the first downward crossing $H_c=.01$. Count the longest connected gain in $N$ where $\dot H+H^2>0$ using event detection. Define opening by the last downward crossing $H_a=.12886$ after acceleration. A common rate allows different acceleration durations. Compare $W_c=(R_c/R_a)^4r_c/r_a$ and $2r_c/E_c$. A share near unity does not establish a thermal spectrum or a particle composition.

* LSODA evolves the source variable $b$, the difference $\Delta U$ and the positive constraint root for $H$. Radau evolves $m_{\rm src},U,H$ directly for $(d,\gamma)=(.02,12),(.035,12),(.05,12)$. Both restart at pulse joins $w=.02,.78,.8$. At accepted steps we require absolute discrepancies below $2\times10^{-10}$ in the constraint and both integrated power balances. The two formulations share the constitutive laws and some code.
* The main thermal quadrature uses 216 frequency and 48 angle nodes, ending at $u=56$, with cubic interpolation on 1201 points uniform in $\log(1+d\Theta)$. The repeat uses 144 and 32 nodes, $u\le50$, different integration variables and 601 interpolation points. On 401 test arguments the largest relative differences in the moments from a direct 320 by 72 calculation are $5.03\times10^{-8}$ and $8.42\times10^{-7}$, respectively. These are sampled checks.
* Each repeated output column must agree within relative tolerance $2\times10^{-6}$ or absolute tolerance $2\times10^{-11}$. The absolute floor dominates tiny entries. In particular it does not resolve residual energies of order $10^{-13}$ to high relative accuracy. The [late proof](bound.md) needs only $e_a\le10^{-9}$. There is no rigorous enclosure of the early trajectory or event count.

For $d=.035,\gamma=12$, the integrated incident power is .0628062. The filter reflects 0.2543%, passes 97.3894% forward and spends the balance on expansion and residual storage. The integrated heat source is .0547907 and integrated thermal escape is .000001149. These are unweighted local powers integrated over proper time to the cut. **The 99.73% retention statistic starts much later** and compares comoving radiation at two times.

The next physical test is to replace prescribed illumination and instantaneous rethermalization with a coupled bulk evolution and a bath with calculable fluctuations. Record the first return and its phase, check the gravitational constraint and boundary stress, then compare the resulting state at $H_a$ with the [late assumptions](bound.md). The bounds allow no new coherent forcing after opening.
