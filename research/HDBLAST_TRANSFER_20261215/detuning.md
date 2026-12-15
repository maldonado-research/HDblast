# A change of sign in the yield from coherent scattering

[Study guide](README.md) · [Interval certificate](detuning_check.py) · [Independent evolution](record_check.py) · [Two-family model](../HDBLAST_WINDOW_20261215/scattering.md)

When a donor and its two daughters have different free energies, the conversion amplitude acquires a changing phase even at constant coupling. Near a return of the first-order amplitude, scattering can **increase** the mean number of pairs left when the interactions stop. Earlier in the same evolution it decreases that number.

In the expanding model of section 3, let $\delta Y(T)$ be the difference in the mean count with and without scattering, divided by the expected initial number of donors. For the same preparation and production coupling $\gamma$ in both runs, there is **exactly one positive zero through time one**. It lies in $(0.366,0.368)$, in every allowed box and in the fixed-density limit. The bounds below are uniform in these models.

| Narrow filter | Coupling interval | Lower bound on $\delta Y(1)/\gamma^6$ |
|---|---:|---:|
| Boson, B | $0<\gamma\le 1/20000$ | 0.000083 |
| Fermion, F | $0<\gamma\le 1/500000$ | 0.000124 |

The absolute changes are extremely small. In B at the largest stated coupling the guarantee at time one is only about $1.3\times10^{-30}$ additional pairs per mean initial donor. The example uses a **donor below the free decay threshold**. It concerns a finite preparation and readout. It supplies no asymptotic decay rate, temperature or evidence for cosmological heating.

## 1. The mechanism in four states

Let $0,1,2,d$ have counts $0,1,2,2$ under $N$. Start in $|0\rangle$ and evolve to time one with real couplings and
$$
 H=\Delta N+\lambda(|d\rangle\langle 2|+|2\rangle\langle d|)
 +\epsilon(A+A^\dagger),\qquad
 A=|1\rangle\langle0|+|2\rangle\langle1| .
$$
Take $\lambda=\Delta=2\pi$. The two-pair states $(|2\rangle\pm|d\rangle)/\sqrt2$ have energies $3\Delta,\Delta$ before production is turned on. The minus state is degenerate with the one-pair level. The first-order amplitude vanishes at readout because $\int_0^1 e^{i\Delta t}dt=0$. At second order the plus amplitude vanishes, but the minus amplitude has magnitude $\epsilon^2/(\sqrt2\Delta)$ by integrating $e^{i\Delta u}$ over $0<u<s<1$. With $\lambda=0$ both excited amplitudes through second order vanish. Thus
$$
 \langle N\rangle_\lambda-\langle N\rangle_0
 =\epsilon^4/(4\pi^2)+O(\epsilon^6).
$$

There is also a finite interval. In the interaction picture the production operator has norm $\sqrt2$ and norm one on the input. Keeping the exact unitary on the left in the iterated integral bounds the remainder after degree three on that input by $(\sqrt2)^3|\epsilon|^4/24$. Odd orders cannot reach the minus state. Without scattering the three-level chain is the symmetric subspace of two independent two-level systems, each with coupling $\epsilon/\sqrt2$. For $\Omega=\sqrt{\Delta^2+2\epsilon^2}$,
$$
 \langle N\rangle_0=4\epsilon^2\sin^2(\Omega/2)/\Omega^2
 \le\epsilon^6/\Delta^4
$$
by $|\sin(\Omega/2)|\le(\Omega-\Delta)/2$. Retaining only the minus probability gives
$$
 \langle N\rangle_\lambda-\langle N\rangle_0\ge
 \epsilon^4\left[(1/\Delta-\epsilon^2/6)^2-\epsilon^2/\Delta^4\right]>0
 \quad(0<|\epsilon|\le0.9).
$$
Indeed $1/\Delta-\epsilon^2/6>|\epsilon|/\Delta^2$ throughout this interval. Direct propagation at $\epsilon=1/4$ gives a gain of about $9.76525\times10^{-5}$ per initial system. The [fixed-phase sign argument](../HDBLAST_WINDOW_20261215/variance.md) does not apply to this interaction-picture drive.

## 2. Fixed scattering strength in the two-family model

Use the [two independent families and their momentum filters](../HDBLAST_WINDOW_20261215/scattering.md). Each production term in $A$ converts $a_i$ into $b_i,c_i$. The bosons $b_i$ are spectators to $S$, which interconverts $c_1,c_2$ and $d_1,d_2$. The count is $N=N_{b_1}+N_{b_2}$. The normalization is $2fV$ for filling $f>0$ in the two donor cubes of $V=m^3$ modes each, $m=4,8,\ldots$. All daughters start empty.

First take $H=\Delta N+\epsilon(A+A^\dagger)+S$ with scattering strength $\lambda$ held fixed. At time one put $h(t)=e^{i\Delta t}$ and $F(t)=\int_0^t h(u)du$. Use the [incoming convolution and record distribution](../HDBLAST_WINDOW_20261215/strength.md) $C=C_m(P)$, $P$ the total momentum of the two produced fermions. With $y=|\lambda|\sqrt C$, the gain coefficient at order $\epsilon^4$ is
$$
 G_4=2f\,\mathbb E[J(h,y)/C],\qquad
 J=2\,\mathrm{Re}\int_{0<u<s<1}
 \overline{h(s)(2F(s)-F(1))}\ h(u)F(u)
 [\cos(y(s-u))-1]\,du\,ds .
$$
The two-pair square supplies the $2F(s)$ part, while the one-pair return contributes $-F(1)$. The occupied pair projects onto the scattering direction with squared overlap $1/(VC)$. The two emission orders give a factor two in amplitude. Averaging the two donor choices and dividing by $2fV$ gives $2f/C$. At zero detuning $J=-k_0(y)$ in the notation of the linked study.

At $\Delta=2\pi$, $F(1)=0$ and $\int_0^1hF=0$. Completing the time triangle to a square gives
$$
 J=\sum_\pm\left|\int_0^1 e^{\pm iyt}h(t)F(t)dt\right|^2
 =\sum_\pm\left|\frac{e^{\pm iy}-1}{(\Delta\pm y)(2\Delta\pm y)}\right|^2
$$
with continuous values at removable singularities. For $z=(y/\Delta)^2$, Euler's sine product yields
$$
 \frac{\Delta^4 J}{y^2}
 =\frac{z^2+13z+4}{8}\prod_{n\ge3}(1-z/n^2)^2 .
$$
The logarithmic derivative $(2z+13)/(z^2+13z+4)-2\sum_{n\ge3}1/(n^2-z)$ decreases strictly on $[0,1]$ and equals zero at one by telescoping. The ratio therefore increases strictly from $1/2$ to $1$. For $0<|\lambda|\le1$ the convolution bound $C\le(9/4)^3$ gives $0<y\le27/8<\Delta$. Since $C$ is [stochastically smaller in B](../HDBLAST_WINDOW_20261215/strength.md), with strict separation,
$$
 f|\lambda|^2/\Delta^4<G_{4,B}<G_{4,F}<2f|\lambda|^2/\Delta^4 .
$$
This comparison holds for the coefficients and their volume limits. The next sections give finite-coupling bounds under a different scaling.

## 3. A prescribed expanding background

Set both couplings to $\gamma$, use $f=1/4$, and vary the stopping time $0<T\le1$ without changing the earlier evolution. Keep the comoving filters from section 2. In the free particle basis set
$$
 a(t)=1+t,\qquad E_\mu(x,t)=\sqrt{\mu^2+4\pi^2|x|^2/a(t)^2}.
$$
The six non-donor species $b_i,c_i,d_i$ have mass $M=10^7$. Both donor masses are $2M-\Delta$, $\Delta=2\pi$. The scale factor changes the energies only. There is no vertex dilution, gravitational pair creation, spinor evolution or backreaction. These choices isolate the effect of a controlled mismatch.

All momentum components have magnitude at most $7/2$. The [Fourier multiplier estimate](../HDBLAST_WINDOW_20261215/dispersion.md) bounds the absolute Fourier sum of each kinetic energy $E_\mu-\mu$ by $1453/(M+\sqrt{M^2-1453})<10^{-4}$ since $12\pi^2(7/2)^2<1453$. For $0\le t\le T$, each forward production phasor differs from $e^{i\Delta t}$ by at most $\eta T$, and each forward scattering phasor differs from one by at most $\eta T$, where $\eta=1/2500$. The same estimates hold for their conjugates. They follow by integrating at most four kinetic energies.

### The first term that distinguishes the runs

Scattering preserves $N$ and first acts with one pair present from each family. A scattering and its reverse are needed in a count expectation. Odd orders vanish by conjugation with $(-1)^{N+N_{d_1}}$. Thus the first possible difference is at degree six in $\gamma$.

Fix two occupied donor holes and the two spectator bosons. For each family $i$ write $h_i(t)$ for its forward production phase, $F_i(t)=\int_0^t h_i(u)du$ and $P(t)=F_1(t)F_2(t)$. The two emission orders give the product $P$. Let $r(t)$ denote the forward scattering phase into a specified pair of outgoing momenta. The incoming momenta are fixed by the holes and spectators. Even when one pair recombines, the recombining family must restore its original donor to interfere with the one-pair amplitude. Conservation fixes the other momentum. Only a diagonal scattering return contributes.

Remove the constant link magnitudes and powers of $\gamma$. Define
$$
 B(T)=\int_0^T r(u)P(u)\,du,\qquad
 R(T)=\int_{0<u<v<T}r(u)\overline{r(v)}P(u)\,du\,dv .
$$
The leading two-pair amplitude is $-P(T)$, the redirected amplitude is $iB(T)$ and the return is $R(T)$. The one-pair amplitude in family $i$ starts with $-iF_i(T)$ and receives $-i\int_0^T\overline{h_j(s)}R(s)ds$ for $j\ne i$. Each of these amplitude statements concerns the indicated path. Terms common to both runs cancel.

Average over independent donor and spectator records as in section 2. For the outgoing pair use the squared scattering link magnitudes multiplied by $V$, since they sum to $1/V$ before this multiplication. The normalized sixth coefficient is $f$ times the record average of
$$
 |B(T)|^2-2\mathrm{Re}\big[\overline{P(T)}R(T)\big]
 +\mathrm{Re}\sum_{i\ne j}\overline{F_i(T)}\int_0^T\overline{h_j(s)}R(s)ds .
$$
The common factor is $2(fV)^2/(2fV\cdot V)=f$, including either count two or the interference factor two. Completing the square integral for $|B|^2$ and interchanging integrations gives the equivalent record expression
$$
 \mathrm{Re}\int_{0<u<v<T}r(u)\overline{r(v)}P(u)
 \overline{\left[2P(v)-F_1(T)F_2(v)-F_2(T)F_1(v)\right]}\,du\,dv .
 \tag{1}
$$

Split the bracket into $-(F_1(T)-F_1(v))F_2(v)$ and its swap. The unsigned time volume of the resulting six-variable integral is
$$
 2\int_0^T v(T-v)\int_0^v u^2\,du\,dv=T^6/45 .
$$
Replacing six unit phasors by their constant-gap counterparts changes a product by at most $6\eta T$. Thus after division by $T^6$ the normalized coefficient differs from the constant-gap result by at most $2f\eta T/15$.

## 4. Certifying the sign and the crossing

For $x=\Delta T$ the constant-gap version of (1) divided by $T^6$ is
$$
 K(x)=\frac{x^2\cos x-9x\sin x-x\sin(2x)-8\cos x-3\cos(2x)+11}{x^6},
 \qquad K(0)=-1/45 .
$$
For example, substitute $F_i(t)=(e^{i\Delta t}-1)/(i\Delta)$ and $r=1$ in (1). The inner integral of $P$ is $[(e^{2i\Delta v}-1)/2-2(e^{i\Delta v}-1)+i\Delta v]/(i\Delta)^3$. Integrating the remaining exponentials gives the expression above. At $T=1$, $K(2\pi)=1/(2\pi)^4$, consistent with section 2.

Write $X(T)=\delta Y(T)/(\gamma T)^6=fK(\Delta T)+E(T)+R_{\ge8}(T)$, where $E$ is the sixth-order phase error. Its bound is $|E|\le2f\eta T/15$. Its derivative is bounded by $12(2f\eta/15)=0.00016$. Indeed the original integration domains grow with $T$ and their integrands at fixed insertion times do not depend on the readout. Their total volume derivative is $6T^5/45$. Differentiating the factor $T^{-6}$ costs the same bound again.

### Higher orders

Apply the [two-family connected graph and tree bounds](../HDBLAST_WINDOW_20261215/scattering.md). Momentum graph estimates are unchanged because the phases have unit modulus. Each tree edge costs at most a further $\exp(10^{-4})<2$ by the kinetic Fourier bound. Rest energies contribute phases independent of momentum. Thus in the tree estimate we may double both the root and edge constants.

Let $g$ be the endpoint of the allowed coupling interval and $A_{2n}$ the order-$2n$ majorant. Use the previous [graph count](../HDBLAST_WINDOW_20261215/redistribution.py) for $4\le n\le60$ and $8M_0(2L)^{2n}/L$ thereafter, with $(M_0,L)=(2140,1228)$ in B and $(252,10000)$ in F. Then
$$
 |R_{\ge8}(T)|\le T^2\sum_{n\ge4}A_{2n}g^{2n-6},\qquad
 |R_{\ge8}'(T)|\le\sum_{n\ge4}(2n+6)A_{2n}g^{2n-6}.
$$
For the derivative, fix the latest insertion at $T$ in the ordered integral. The same pointwise majorant applies, with simplex volume $T^{2n-1}/(2n-1)!$. Differentiating $T^{-6}$ adds the other six. The geometric tail and its differentiated sum both converge. The bounds after removing the displayed $T^2$ in the first estimate are

| Model | Orders 8 through 120 | Orders above 120 | Derivative, all orders 8 and above |
|---|---:|---:|---:|
| B | $<0.00006353$ | $<10^{-83}$ | $<0.001$ |
| F | $<0.00002203$ | $<10^{-83}$ | $<0.001$ |

For each fixed order the connected momentum sums converge by the same Riemann argument as in the [uniform study](../HDBLAST_WINDOW_20261215/window.md), since the added phases are continuous on compact supports. The uniform tail allows taking the volume limit of the count difference. Bounds on differences of $X$ between any two times pass to the limit as well.

### A rational sign test

The Taylor polynomial for $K(x)$ through degree 48 in $x$ is a polynomial of degree 24 in $x^2$. The integral (1) at unit duration is an integral of cosines with frequency arguments $x z$, $|z|\le2$, since the four production times enter as a difference of two sums. Its unsigned measure is $1/45$. The error in derivative order $d=0,1$ is at most
$$
 \frac{2^d(2|x|)^{50-d}}{45(50-d)!}.
$$
The [certificate](detuning_check.py) checks all 25 polynomial coefficients independently by integrating the series over the ordered times. It bounds the polynomial on each interval by converting the affine rescaling of $x^2$ to Bernstein form and using the smallest and largest control coefficients. For the derivative it also multiplies by $2x$. Including the Taylor errors gives

| Test | Bound |
|---|---:|
| $0\le x\le2.2$ | $K(x)<-0.00117$ |
| $2.5\le x\le44/7$ | $K(x)>0.0006377$ |
| $2.19\le x\le2.52$ | $K'(x)>0.008$ |
| $T=0.366$ | $K(2\pi T)<-0.0000615$ |
| $T=0.368$ | $K(2\pi T)>0.0000743$ |

Combining the bounds gives $X<-0.00020$ through $T=0.35$ and $X>0.000075$ from $T=0.40$ through one. Between 0.35 and 0.40 the lower bound on $X'$ exceeds $0.011$. The endpoint checks give $X(0.366)<0<X(0.368)$. This proves existence and uniqueness, also for the continuous limiting curve by the same strict slope inequality. Any common distribution of stopping times supported entirely in either sign interval preserves its sign.

## 5. Who supplies the energy?

The states are prepared in the uncoupled basis. One explicit protocol turns both interactions on suddenly at time zero and off at $T$. The particle count is read immediately. A sudden switch leaves the state continuous, so it leaves that count unchanged. The subsequent diagonal free dynamics preserves it. Smoother ramps can change the interference and require a new calculation.

The mean initial switch work is zero because the input has zero interaction expectation. In the static models of sections 1 and 2 the total energy during the pulse is conserved. The final switch work, defined positive into the system, is $-\langle H_{\rm int}\rangle_{T^-}=\Delta\langle N\rangle_T$ after removing conserved energy offsets. The extra bare energy at readout is therefore supplied by the switch.

In section 3 the exact mean energy balance is
$$
 \langle H_0(T)\rangle_T-\langle H_0(0)\rangle_0
 =-\langle H_{\rm int}\rangle_{T^-}
 +\int_0^T\langle\partial_t H_0(t)\rangle_t\,dt .
$$
The integral is nonpositive for the prescribed expansion. The left side equals $\Delta\langle N\rangle_T$ plus the change in total kinetic energy, which can include redistributed donor momenta. A positive count difference alone does not fix the difference in switch work. With donor mass $2M-\Delta<2M$, an isolated on-shell donor cannot decay to these two free particles in a static energy-conserving process. The sign change here describes interference under a specified finite-time protocol.

## Reproduction and scope

With the prior study in the sibling directory shown in the links, run

~~~sh
python3 -I -B detuning_check.py
python3 -I -B record_check.py
~~~

Both use the Python standard library. The first verifies the prior graph script's digest, performs rational interval tests, and compares the ladder and the triangle integral with direct numerical calculations. The [second](record_check.py) uses fourth-order Runge–Kutta on a five-state series and independent nested Simpson quadrature on (1). It checks one momentum record at resonance, at constant mismatch, with expansion and under a lighter-mass stress test. It also checks six readout times including both bracket endpoints. For the expanding record at time one the two calculations give approximately $0.000641623713$ before multiplying by $f$. These floating-point checks test the reduction. The sign certificate uses the analytic bounds and rational arithmetic. The record calculation does not evolve the entire many-body system.
