# Can all carriers in a class use one transmission setting?

[Study](../README.md) · [Rational checks](split.py) · [Prescribed beam](../../HDBLAST_POSITIVE_TRACKING_20261227/README.md)

**Yes, in the instantaneous thermal port model.** At each direction and time one real rotation per residence class suffices. Its power transmission stays below 0.932. From emitter age 0.05 through 0.80, the local entropy allowance exceeds the input energy by more than 4.53% in temperature-weighted units. The mechanical budget needs less than 3.7%. Earlier the required excess is nonpositive. The prescription keeps the carrier lists fixed as the material cools. It removes the need to switch whole harmonic multiplets on and off one at a time.

This result assumes independent thermal inputs at each frozen age, vacuum on the second port, and local access to the entire unused output. It treats changing the rotation as free. The derivative bound below tests regularity in time. Implementing the settings on propagating waves still requires a causal device with a frequency response and an energy balance.

## Keep the same carriers while the material cools

Use the [smoothed corrected power](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) for residence times $\tau$ and $2\tau$, $0<\tau\le0.00016$, with sine-squared averaging width $0<\delta\le10^{-5}$. All times are emitter proper times in anti-de Sitter units with $c=\hbar=k_B=1$. Write $T$ for its material temperature, $T_{\rm ref}=10^6$ and $q=\sin^3\theta$ for direction. Take $q\ge10^{-8}$ on the beam. At fixed $q$, for each scalar harmonic degree $n-1$ with $n\ge2$ and multiplicity $n^2$ set
$$
 \omega_n=\frac{\sqrt{n^2-1}}{1.8 q^{1/3}},\qquad
 h=\frac1{1.8 T q^{1/3}},\qquad x_n=\omega_n/T.
$$
Include all carriers with $136000\le\omega_n\le22560000$. Assign class $i=0,1$ by the parity of $\lfloor\omega_n/80000\rfloor$. Even intervals feed $\tau$ and odd intervals feed $2\tau$. The band stays fixed in physical angular frequency, in inverse model time. The previous estimates $0.68<T/T_{\rm ref}<1.41$ and $h<1/2000$ imply that the retained band contains $[0.2,16]$ in $x$. The full range lies between $0.136/1.41$ and $22.56/0.68$. Each $(n,\omega)$ determines a unique $q$. The prescription treats the $n^2$ copies identically, with continuous normal frequency and a blocked monopole.

Normalize power per direction by a common factor $C=800(T/T_{\rm ref})^5/I_4$, with $I_4=24\zeta(5)$. In these units let $P_i$ be the physical injection demand per $dq$ divided by $C$, including the factor one half for each branch. The [harmonic count](../../HDBLAST_THERMAL_BANDS_20261226/modes.md) gives available power
$$
 E_i=h^3\sum_{n\in i}n^2 x_n^2 m_n,\qquad m_n=(e^{x_n}-1)^{-1}.
$$
The [frequency assignment](../../HDBLAST_RADIATION_STORAGE_20261226/spectral.md) retains a subset of these degrees, giving $E_i>0.4745 I_4>11.388$. The all-degree upper estimate gives $E_0+E_1<25.2$. Consequently $E_0^2+E_1^2<321$ by maximizing at an endpoint with one class at 11.388. The smoothed demand satisfies $P_i<0.442 I_4$.

Set $t_i=P_i/E_i$ at every age and direction, taking zero off the beam. In each class use the same rotation on a thermal input and its vacuum partner,
$$
 \begin{pmatrix}
 \sqrt{1-t_i}&-\sqrt{t_i}\\
 \sqrt{t_i}&\sqrt{1-t_i}
 \end{pmatrix},
 \qquad 0\le t_i<0.442/0.4745<0.932.
$$
The first output returns locally. The second supplies the store. Their mean carrier energies sum to the original energy. The prescribed power per angle and branch remains unchanged, so its intensity evolution gives exactly the previous stored power and outgoing normal stress under the same escape law.

## Count only the entropy lost locally

The two outputs are generally correlated. For $S(m)=(1+m)\log(1+m)-m\log m$, [the accessible source](../../HDBLAST_JOINT_EMISSION_20261219/modes.md) loses $S(m)-S((1-t)m)$ at the split. Subtract the transmitted energy in temperature units to define
$$
 D(t)=S(m)-S((1-t)m)-t x m,\qquad m=(e^x-1)^{-1}.
$$
Here $D(0)=D'(0)=0$ and
$$
 D''(t)=\frac{m}{(1-t)[1+(1-t)m]}\ge\frac{e^{-x}}{1-t}.
$$
Integrating the first three terms of the geometric lower bound twice gives $D(t)\ge e^{-x}(t^2/2+t^3/6+t^4/12)$. This bound applies even if every degree in a class is partly open.

For each class the coefficient of this polynomial in the normalized excess per $dq$ is at least
$$
 B_i=h^3\sum_{n\in i} n^2 x_n e^{-x_n}>2.86.
$$
To verify the bound put $z=nh$, $F(z)=z^3 e^{-z}$ and $G(z)=z^2e^{-z}$. Each summand is at least $h[F(z)-hG(z)]$ since $z-h\le x_n\le z$. Use only cells $[z-h,z]$ contained in one selected frequency interval and in $[0.2,16]$. Let $d=80000/T$. The integral of $F$ is 6 and its total variation is less than $v=2.7$.

* A centered primitive of the alternating indicator minus one half has magnitude at most $d/4$. Integration by parts costs at most $vd/4$ from half the integral.
* The two tails cost at most $0.2^4/4+e^{-16}(16^3+3\cdot16^2+6\cdot16+6)$. Discarding incomplete cells costs at most $2h(3/d+v)$ since each period loses at most $2h$ in its selected interval and the sum of period maxima is bounded by the period averages plus variation.
* Replacing cell integrals by right endpoint values costs at most $hv$. The subtraction involving $G$ costs at most $h(2+2h)$ by unimodality. Substituting $0.08/1.41<d<0.08/0.68$ proves the bound.

Write $P=\int\sum_i P_i\,dq$ and $Q=\int\sum_i t_i^2\,dq$ at a fixed age. From age 0.05 the [smoothed beam bounds](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) give $P>11.2 f$ and combined angular support of length at most $L=1.252 f$, with $f$ the beam width scale. By Cauchy–Schwarz and the power mean inequality,
$$
 Q\ge\frac{P^2}{321L},\qquad
 \int\sum_i t_i^k\,dq\ge Q\left(\sqrt{\frac{Q}{2L}}\right)^{k-2},\qquad k=2,3,4.
$$
The square root exceeds $r=0.353$. The local entropy current $j_{\rm loc}$ therefore satisfies
$$
 \frac{Tj_{\rm loc}}{CP}-1\ge
 \frac{2.86\,(11.2)}{321\,(1.252)}
 \left(\frac12+\frac{r}{6}+\frac{r^2}{12}\right)>0.0453 .
$$
Even the quadratic term alone gives more than 0.0398. At earlier ages $D\ge0$ suffices. At zero power the current vanishes. This entropy inequality is a necessary budget test. It gives no method for harvesting work from the return port.

## How fast must the amplitudes change?

At fixed $q$ and class, let $e_n=C h^3 n^2 x_n^2m_n$ and $e=\sum e_n$ be physical powers. Only $m_n$ varies in $e_n$ since the other temperature powers cancel. The smoothed state has $U>0.047986$ and $|U'|\le0.205+(1.801+0.205)/2+4\tau<1.21$ from $U=(\Sigma+p_e)/2-\tau J$, using smoothed quantities throughout. With $T/T_{\rm ref}=\sqrt{U/0.10278215}$, $|T'/T|<13$ and
$$
 L_n=(\log e_n)'=\frac{x_n}{1-e^{-x_n}}\frac{T'}T,\qquad |L_n|\le(1+x_n)|T'/T|<445.
$$
Primes here denote age derivatives. Put $\alpha_n=e_n/e$, $p=CP_i$ and $\phi=\arcsin\sqrt{p/e}$. The splitting angle and transmitted real envelopes satisfy
$$
 e|\phi'|^2=\frac{|(\sqrt p)'-\sqrt p\,\overline L/2|^2}{1-t_i},\qquad
 \sum_n |(\sqrt{p\alpha_n})'|^2=|(\sqrt p)'|^2+\frac p4\operatorname{Var}_\alpha(L_n),
$$
where $\overline L=\sum\alpha_n L_n$. The quotient rule gives $\alpha_n'=\alpha_n(L_n-\overline L)$. The centered term cancels in the sum. All slopes have one sign at any given age, so the extra term is at most $p\,445^2/16$ by the range bound on variance. The formulas hold almost everywhere with weak square-root derivatives. The earlier causal smoothing gives a square-integrable derivative for $\sqrt p$, and $1-t_i>0.068$. Thus the rotation has finite weighted derivative cost over the model interval.

This regularity is in emitter time at fixed input labels. The sharp frequency partition can still require a long temporal response. Frequency sidebands at fixed degree change direction. Their work, the entropy of correlated time modes, reflected propagation and storage stresses require their own dynamical tests.

Run **python3 -IB split.py** here for the rational inequalities. The script uses the bounds from the linked source studies.
