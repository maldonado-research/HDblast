# Same transmission, different pressure

[Study](README.md) · [Exact bounds](budget.py) · [Numerical examples](witness.py) · [Reversed filter test](coherence/uncut.md) · [Energy and entropy](entropy/README.md)

**At each fixed age in the interval from 0.10001 to 0.52 there is a passive temporal filter that sends a stationary thermal input into the required power and normal momentum flux.** This holds for a reciprocal two-port at every nonzero angular degree. Reversing that device leaves the complex through transfer unchanged but exceeds the shell's storage limit at every age tested. The phase of the reflected field accounts for the difference.

We also give two constructions limited to a finite set of degrees. One uses short feedback loops and equal final arms. The simpler one dispenses with the loops. In all three positive examples **more than 2.4% of the emitted power lies beyond the original outer edge**. Matching the two moments leaves a different radiation field to propagate.

## Which problem is being solved?

Freeze the [source solution](../HDBLAST_RETURN_PATHS_20261227/launch.md) separately at each proper age $0.10001\le s\le0.52$. The radius $e=1.8$ is fixed. Use light speed and anti-de Sitter length one. Write $A=\sqrt{1+e^2}$, $g=3A/e-e/A$, $\Sigma_r=0.10278215$ and $\xi=s-0.05$. The surface energy density $\Sigma$, prescribed power per area $J$ and angular scale $f$ are
$$
\Sigma_i=\frac{A-\sqrt{A^2-8/e^2}}{2e},\qquad
\Sigma=\frac{g}{8+(g/\Sigma_i-8)\exp(g\xi)},\quad
J=\Sigma(g-8\Sigma),\quad C_\Sigma=800(\Sigma/\Sigma_r)^{5/2},\quad f=1.01J/C_\Sigma .
$$
Use $q=\sin^3\theta$ for angle from the normal, $D(q)=1-\sqrt{1-q^{2/3}}$ and $\ell=10^{-8}$. The reference power is uniform in quantile $0\le v\le1$ with
$$
G(v)=v+\frac{v^{1/3}+1-(1-v)^{1/3}}8,\qquad
q_{\rm old}=\ell+fG(v),\qquad d=\int_0^1D(q_{\rm old})\,dv .
$$
The outgoing normal momentum per area per source time must be $J(1-d)$. For orientation, $0.7023<2d/f^{2/3}<0.734$. Use the [lower sum for $G^{2/3}$](../HDBLAST_THERMAL_RESONANCE_20261227/force.md) and, for the upper bound, Jensen's inequality at mean $G=0.625$ and $q_{\rm old}^{2/3}<0.0042$.

Adopt the [stationary junction](../HDBLAST_JOINT_EMISSION_20261219/junction.md) and [material and pressure law](../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md). Internal stored radiation density $B$ has pressure $B/3$, material $U$ has pressure $U$ and stored work $V$ has pressure $-V$. The force and energy equations with reserve $R$ require
$$
K=\frac{e}{6(A-2e\Sigma)},\qquad V_*=KJd,\quad V=V_*-B/3\ge R=5\times10^{-6},
\quad U=\Sigma-V_*-2B/3 .
$$
Thus $B_{\max}/J=3(Kd-R/J)$. At the first age it lies [between 0.00024347 and 0.0002435](../HDBLAST_RETURN_PATHS_20261227/selective/README.md) and it increases here by the pressure derivative bound. We grant balanced internal momentum and local recovery of every unused output. No other field leaves the source. We count no extra hardware stress. A real guide, support, dissipative reservoir or radial path could change this force law.

For a trial $0\le B/J\le0.00023$ use the **actual model temperature** $\Theta=10^6\sqrt{U/\Sigma_r}$, $C_U=800(\Theta/10^6)^5$. The [bounds](budget.py) give
$$
0.109<\Sigma<0.1927,\quad 0.00005<f<0.00021,\quad
U/\Sigma>0.9985,\quad C_U/C_\Sigma>0.996,\quad 1.02\times10^6<\Theta<1.41\times10^6 .
$$
The stationarity assumption concerns the scattering calculation at these given inputs. The source consumes energy in the underlying shell model. An indefinitely maintained steady state would need replenishment.

## One temporal port per harmonic copy

At degree $n-1$, $n\ge2$, count all $n^2$ copies with independent thermal inputs. Each is one temporal field with the continuum $\omega\ge\sqrt{n^2-1}/e$. Other incident ports are vacuum. We count mean normally ordered energies. Reflect the monopole trivially. In the capped cases do the same for $n>N=1300000$. Inactive channels store nothing. The [hot power measure](../HDBLAST_THERMAL_BANDS_20261226/modes.md) including multiplicity has two useful forms. For $x=\omega/\Theta$, $I=24\zeta(5)$, $g_0(x)=x/(\exp x-1)$ and $q=(\sqrt{n^2-1}/(e\omega))^3$,
$$
 \frac{dP_n}{C_U}=\frac{3n^2g_0(x)\,dx}{I(e\Theta)^3},
 \qquad \frac{1}{C_U}\frac{dP_n}{dq}=\frac{h}{I}[F_4(x_n)+h^2 F_2(x_n)],
$$
where $h=1/(e\Theta q^{1/3})$, $x_n=h\sqrt{n^2-1}$, $F_j=x^j/(\exp x-1)$. Use the absolute Jacobian. Direction at fixed degree varies with frequency. A separate independent filter at every pair of frequency and direction is unnecessary.

Choose a width $1.06f\le Q\le1.40f$, $r=Q^{1/3}$, $M=e\Theta r$, so $92000<M<123000$. The checker uses $M^3=(e10^6)^3(1.01/800)\Sigma_r(g-8\Sigma)(U/\Sigma)^{3/2}Q/f$. For each active degree set
$$
 \omega_c=\frac{\sqrt{n^2-1}}{er},\quad u=\omega/\omega_c,\quad t=q/Q=u^{-3},
 \quad \alpha_j=(j+1/2)\pi/12,\quad p_j=-\sin\alpha_j+i\cos\alpha_j,\qquad
 P(z)=\prod_{j=0}^{11}(z-p_j).
$$
Here $z$ is the Laplace frequency divided by $\omega_c$. The poles are stable and paired, and $|P(iu)|^2=1+u^{24}$ by factoring the polynomial. This gives a Butterworth high-pass weight
$$
 W=\frac{u^{24}}{1+u^{24}}=\frac{1}{1+t^8}.
$$

## A reciprocal realization and its reversal

With $0\le\beta\le1$ and $a=(1-\beta)^{1/24}$ take
$$
 S(z)=\frac{1}{P(z)}
 \begin{pmatrix} P(az)&\sqrt\beta\, z^{12}\\
                  \sqrt\beta\, z^{12}&-P(-az)\end{pmatrix}.
$$
Use port 1 for the hot input and port 2 for the exterior. The matrix is symmetric. At $z=iu$ the diagonal numerators are negative conjugates of one another, the through numerator is real and each column has norm one. This gives a lossless causal two-port with transmitted power fraction $\beta W$ and no auxiliary cold inputs. The transfer is defined on the entire frequency axis, with no incoming thermal power below propagation threshold. This is a temporal port model. Its dependence on angular degree, including any projection onto finitely many degrees, has no demonstrated spatially local realization on the shell.

**Count both outputs.** For a stable rational lossless system in a minimal realization, define the state energy as the integral of the squared free output from that state to infinite future. It is a positive quadratic form by observability. For any past preparation starting from zero, switch the input off now and use Parseval and unitarity on the entire history. This energy equals accumulated incident energy minus accumulated outgoing energy. Differentiation gives the exact power balance. Polarize the balance between two steady unit drives at frequencies $\omega,\omega+\epsilon$ on one input column $c$. With time convention $\exp(i\omega s)$ the beat coefficient of the energy is
$$
 \frac{1-c(\omega)^\dagger c(\omega+\epsilon)}{i\epsilon}
 \longrightarrow i c^\dagger\partial_\omega c .
$$
Transients can be taken to zero by stability. This accounts for radiation in this realization. Other physical stores or a change of reference planes require a new calculation.

Define $\phi(u)=\partial_u\arg P(iu)=\sum_j\sin\alpha_j/[\sin^2\alpha_j+(u-\cos\alpha_j)^2]$. The stored energy per incident power on the hot side is
$$
 E_{\rm fwd}=\frac{\phi(u)-(1-\beta W)a\phi(au)}{\omega_c},\qquad
 E_{\rm rev}=\frac{\phi(u)+(1-\beta W)a\phi(au)}{\omega_c}.
$$
The second expression applies on exchanging hot and exterior ports. The through transfer, including phase, is identical. In the reflection numerator the phase derivative changes sign. A change of port orientation at fixed reference planes is physical here.

For $k=0,2,\ldots,22$ put $c_k=\csc((k+1)\pi/24)$. Then
$$
 \Psi(u)=(1+u^{24})\phi(u)=\sum_k c_k u^k,\qquad
 \omega_c E_{\rm fwd}=\frac{\Psi(u)-a\Psi(au)}{1+u^{24}} .
$$
Indeed the sum of Lorentzians times $1+u^{24}$ is a polynomial of degree at most 22. Its coefficients at zero are $\sum_j\sin((k+1)\alpha_j)$ by expanding each quadratic denominator, giving the stated coefficients by the finite sine sum and zero for odd $k$. Since $a^{24}\le a^{k+1}\le1$, we have
$$
 0\le E_{\rm fwd}\le \beta\phi(u)/\omega_c,\qquad E_{\rm rev}\ge\phi(u)/\omega_c .
$$

## Capped alternative with feedback

Use a frequency-independent splitter to admit power fraction $\beta$, then the full filter with unit transmission scale ($a=0$). The selector now stores $\beta\phi(u)/\omega_c$ per unit original hot power. Send the filtered wave through the [crossed paths](cascade/README.md) with lifetimes $0.00016$ and $0.00032$, center 1000, flight $2\times10^{-10}$ and return amplitude 0.9999. Each arm carries half the input through both loops, in opposite orders. The scalar causal transfers commute, so the final outward signal is their product and the difference port receives zero signal. The [single-stage calculation](coherence/README.md) explains why two unequal paths with only one loop each generally lack exact balance.

Let $L$ be the crossed power gain for this case and one for the bare reciprocal design. The total hot fraction reaching the exterior is $\beta W L$. Auxiliary inputs are empty and later stages do not return fields upstream. These are important assumptions. Feedback reuses intense fields, and the model permits large effective prompt transmission. The reciprocal alternative also drops the original individual resonator constraints. None of these examples overturns an exclusion requiring specified separate resonators, a low direct fraction or a sharp angular boundary.

## Matching power and force

Sum over active degrees, including all copies in $dP_n$. Write
$$
 m_0=\frac{\sum\int WL\,dP_n}{C_U Q},\qquad
 m_1=\frac{\sum\int 2DWL\,dP_n}{C_U Q^{5/3}} .
$$
Choose $\beta=J/(C_U Qm_0)$ to match power. The deficit of the output is $d_{\rm out}=Q^{2/3}m_1/(2m_0)$. All bounds below are uniform in the trial inventory.

**Incident density.** Before a degree cutoff, for $q\ge\ell$ the [hot density per unit $q$](coherence/README.md) divided by $C_U$ lies between 0.99979 and 1.00021. Including $L$ lowers the lower bound to 0.9824 or better by the [thermal cascade estimate](cascade/README.md). At $0<q<\ell$ an upper bound of 6 suffices. Indeed $0.8nh\le x_n\le nh$ gives $F_4(x_n)+h^2 F_2(x_n)\le0.8^{-4} F_4(0.8nh)$. For $h\le5$ bound the right sum by the integral plus one mesh width times the maximum, below 5. For $h>5$ the function decreases beyond $0.8h$ and the sum starts at $n=2$. Thus the upper ratio is at most $0.8^{-5}+0.8^{-4}(5)(5)/I<6$.

**Moment integrals.** Use $t=q/Q$, $t_0=\ell/(1.06\min f)$ with conservative $\min f=0.00005$, and
$$
 A_p=\int_0^\infty\frac{t^{p-1}}{1+t^8}\,dt=\frac{\pi}{8\sin(p\pi/8)},\qquad
 q^{2/3}\le2D=q^{2/3}+D^2\le q^{2/3}+q^{4/3}.
$$
For upper bounds, extend the positive integrals to infinity and add the tiny interval $t<t_0<0.00019$ with its own density bound. This gives
$$
 m_0\le1.00021 A_1+6t_0<1.028,\qquad
 m_1\le1.00021(A_{5/3}+0.0045 A_{7/3})+6t_0(0.004)<0.648 .
$$

For lower bounds keep $t_0\le t\le2$. The discarded integrals of $W$ and $t^{2/3}W$ are at most $t_0+1/(7\cdot 2^7)$ and $t_0+3/(19\cdot 2^6)$, respectively. Charge for missing degrees $n>N$ using the following cells. Charge the entire first cell from 0 to 1 even though its retained portion has $t\ge t_0$.

| Right endpoint $b$ | Lower bound $z$ on $x_{N+1}$ | Upper bound on cell average $t^{2/3}$ over the full cell |
|---:|---:|---:|
| 1 | 10.56 | 0.60 |
| 1.25 | 9.80 | 1.17 |
| 1.50 | 9.22 | 1.32 |
| 2 | 8.38 | 1.59 |

Here $x_{N+1}>N/(M b^{1/3})$. For $q\ge\ell$, $h<0.0005$ and successive $x_n$ are at least $h$ apart. Charge the first omitted term at $6h$ and the rest by integrating the decreasing tail of $F_4+h^2F_2$ from $z$ upward. The resulting bound on the missing density is
$$
 \delta(z)=\frac{1}{I}\left[0.003+
 \frac{z^4+4z^3+12z^2+24z+24+0.0005^2(z^2+2z+2)}{\exp z-1}\right].
$$
Subtract the sum of each cell length times its left endpoint $W$ times $\delta(z)$ from 0.9824 times the retained integral. For the second moment include the last table column in the subtraction. This also bounds the uncut case conservatively.

The [rational checks](budget.py) give $m_0>0.975$, $m_1>0.6100$. In particular $1.01(1.06)(0.996)m_0>1$, so $0<\beta<1$. At $Q=1.06f$ the output has $2d_{\rm out}/f^{2/3}<0.7023$, and at $1.40f$ it exceeds 0.734. Without either loops or degree truncation $m_0>1.024$ by using 0.99979 and no missing degrees. In that case the lower endpoint can be raised to $1.11f$.

**Uniqueness at fixed inventory.** Under the normalized output measure,
$$
 \partial_{\log Q} d_{\rm out}=8\,\operatorname{Cov}_{\rm out}(D,1-W)>0 .
$$
This follows by differentiating the bounded weight at fixed $q$ and $\Theta$. The underlying degree mask and loop gains do not depend on $Q$. Both arguments of the covariance are strictly increasing in $q$, so the expected product of their differences on two independent draws is positive. Thus for every trial $B$ one width matches the momentum, and that width varies continuously with $B$.

**Where the beam differs.** At $1.18\le t\le1.50$ one has $q>\ell+1.25f$ and $\delta(9.22)<0.047$. A 32-cell right sum of $(0.9824-0.047)W$ there, divided by 1.028, exceeds 0.024. Beyond $q=2f$ the fraction is below $1.00021(1.4/2)^7/(7\cdot0.975)<0.013$. A portion of the extra radiation therefore lies between the old edge and $2f$. A resolved angular measurement in the model could reject the original profile. No such measurement is assumed.

## Storage including the rejected wave

For the capped designs, the filter energy, including reflection, obeys
$$
 \frac{B_{\rm filter}}{\beta C_U Q}
 \le\frac{3}{I\Theta M^3}\sum_{n=2}^N n^2\int_0^\infty
 \phi(u)g_0(u\sqrt{n^2-1}/M)\,du .
$$
We extended the physical interval $u\ge r$ down to zero. The factor $\omega_c$ cancels in the change of variables. Multiplying this integral by another $W$ would lose the energy of rejected waves.

The weighted sum including $M^{-3}$ is below 1642. The checker bins $p=n/M$ up to 15 in widths $1/16$, allowing at most $1/16+1/92000$ for the count divided by $M$ in each bin. Use the right endpoint for $p^2$. For decreasing $g_0$ use the left endpoint minus $1/92000$, floored at zero, times the left endpoint of a $1/32$ interval in $u$. Bound $\phi$ from above using each pole's minimum distance to that interval. Beyond 4 use the full integral $\int_0^\infty\phi=6\pi<19$ and the value bound at 4. The checker rounds sines outwards and uses a positive degree-11 exponential sum.

For the crossed device add, per $\beta C_U Q$, at most
$$
 2.45\times10^{-8}(1.00021)(1.0262)+6(0.00019)(0.00048).
$$
These are the uncut hot [row and flight bounds](cascade/README.md) integrated with $W$, and the all-frequency bound on the small-$q$ interval. Dropping degrees cannot increase absolute inventory. Since $J=\beta C_U Q m_0$, both capped cases give $B_{\rm calc}/J<0.000201$.

## Removing the degree cutoff

In the forward reciprocal device keep every $n\ge2$. Use $Q\ge1.11f$ and $m_0>1.024$ to obtain $a>0.915$. Set $I_j=j!\zeta(j+1)$. With $h'=u/M$, the cell $[(n-2)h',(n-1)h']$ has $y+2h'\ge nh'$ and $g_0(y)\ge g_0(h'\sqrt{n^2-1})$. Integration gives
$$
 \frac{1}{M^3}\sum_{n\ge2} n^2g_0(h'\sqrt{n^2-1})
 \le \frac{I_3}{u^3}+\frac{4I_2}{Mu^2}+\frac{4I_1}{M^2u}
 \le 6.50\max(1,u^{-3}).
$$
In the storage integral start at $r$ and replace $\phi$ by the actual $\omega_c E_{\rm fwd}/\beta$. For $u\ge1$ retain the earlier bound $\phi$ with integral below 19. For $r\le u\le1$ use
$$
 \frac{\omega_c E_{\rm fwd}}{\beta}
 \le c_0\frac{1-0.915}{1-0.915^{24}}+\sum_{k=2,4,\ldots,22}c_k u^k .
$$
The constant term uses $(1-a)/(1-a^{24})=1/(1+a+\cdots+a^{23})$. Integrate against $u^{-3}$. The three bounds for $k=0,2,\ge4$ are $1/(2r^2)$, $\log(1/r)<3.4$ and $1/(k-2)$. Use $1/(\Theta r^2)=e^2\Theta/M^2$ before inserting the endpoint bounds. The resulting [inventory](budget.py) satisfies $B_{\rm calc}/J<0.000176$.

**Closing the temperature equation.** The integrals are continuous on the closed trial interval. The bounded temperature range supplies an integrable thermal envelope, and the last estimate controls the infinite storage sum uniformly with $r>0.037$. At zero trial energy $B_{\rm calc}-B>0$ and at $B/J=0.00023$ it is negative. A zero therefore exists in each construction. The calculation proves neither a unique joint solution nor dynamical stability. Changing $Q$ in real time would change the internal state and could cost work.

## Reversal fails even with retuning

The [first-age test](coherence/uncut.md) derives a storage cost above $0.001J$ for the all-degree selector after a grey splitter. Its lower bound needs only $E\ge\beta\phi/\omega_c$ and transmitted fraction at most $\beta W$. Both hold even more strongly for the reversed reciprocal device. The finite block in that test alone also violates the first-age ceiling.

The [following bound](reverse.py) excludes the reversed all-degree design **throughout the interval** for $1.06f\le Q\le1.40f$. Allow any pressure-compatible inventory, even beyond the positive existence search. Then $K<0.220$, $d<0.0013$, $B_{\max}/J<0.00086$ and
$$
 U/\Sigma>1-1.7(0.220\cdot0.0013+2\cdot0.00086/3)>0.998 .
$$
Thus $C_U/C_\Sigma>0.995$, $\Theta>1.02\times10^6$, $68000<M<123000$ and $r<0.068$. The uncut moment bounds still apply, giving $\beta<0.92$ and $a>0.89$. On $r\le u\le1/4$, both $\phi(u)$ and $\phi(au)$ exceed 7.1 and $W\le4^{-24}$. Hence $\omega_c E_{\rm rev}/\beta>2(7.1)$. The [lower integral for the degree sum](coherence/uncut.md) still gives $6.49/u^3$ after division by $M^3$. Using $\Theta r^2=Mr/e$ gives
$$
 \frac{B_{\rm rev}}J>
 \frac{3(7.1)(6.49)(1-16\cdot0.068^2)e}{24.89(123000)(0.068)(1.028)}
 >0.00107 .
$$
This contradicts the reserve. The same input produces exactly the same transmitted signal on reversal, yet the required stationary inventories cannot both fit. Allowing different filters, angular truncation or other stresses changes the test. In particular this exclusion does **not** apply to the capped reciprocal example.
