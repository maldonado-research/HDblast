# How much energy must an arbitrary coherent pulse leave in the charged field?

**A fixed-direction, spatially homogeneous Dirac problem admits an integrated lower bound even when the electric field reverses arbitrarily often.** It needs no rule for counting successive crossings, no assigned conductivity and no lower bound on the instantaneous pair production rate. The key quantity is the net impulse by the time of observation. A pulse returning to zero impulse gets only a zero lower bound.

In the finite momentum model below this suffices to exclude a large drain of the rolling scalar through $t=.002$ for both archived launches. For example, at a proposed RMS impulse of 29898 with positive curl modes 3 and 12, the charged modes would require over 5.48 comoving units, while the combined field and charge budget is below 5.01. This example allows both waves to act along the same local line, as in two equal regions with opposite short fields. The original mixed smooth profiles generally rotate the local field and require a separate estimate.

The argument uses a scattering inequality related to the nonlinear Fourier energy formula in [selective excitation, Theorem 1.7.1](https://arxiv.org/abs/0903.4363). We derive the one-sided inequality in Dirac units. The physical content of the application is the conversion from fixed-axis survival to an energy cost with moving endpoint bases, followed by the shell work comparison. The underlying scattering inequality has a substantial prior literature.

## 1. A logarithmic integral for a spinor

In conformal time $\eta\in[0,T]$, write
$$
 i\psi'=\begin{pmatrix}
 k+A(\eta)&h(\eta)\\ \overline{h(\eta)}&-k-A(\eta)
 \end{pmatrix}\psi .
$$
Here $k$ is a real longitudinal momentum, $A$ is a real absolutely continuous impulse with $A(0)=0$, and $h$ is square integrable. They are the same functions for all $k$. A diagonal unitary transformation removes $A$ and changes $h$ to $f$ with $|f|=|h|$. Give both components a further common phase $e^{ik\eta}$ and start the upper component at 1, the lower at 0. Denote them by $a,b$. The new equations analytically continued to complex $z$ in place of $k$ are
$$
 a'=-ifb,\qquad b'=2izb-i\bar f a .
$$

The survival amplitude $a_T(z)=a(T,z)$ is entire by iteration of the integral equation on a finite interval, uniformly on compact sets of $z$. For real $k$, its modulus equals that of the original upper-to-upper matrix entry. Since
$$
 (|a|^2+|b|^2)'=-4\operatorname{Im}(z)|b|^2 ,
$$
$|a_T|\le1$ on the closed upper half-plane. For $z=i\gamma$, $\gamma>0$, the integral for $b$ uses the causal kernel $e^{-2\gamma\eta}$ of $L^1$ norm $1/(2\gamma)$ on the positive half-line. Young's inequality and then Cauchy–Schwarz give
$$
 \|b\|_2\le\|f\|_2/(2\gamma),\qquad
 |1-a_T(i\gamma)|\le M_f/(2\gamma),\qquad M_f=\int_0^T |h|^2d\eta .
$$

For $\gamma>M_f/2$, compose $a_T$ with the disk map $z=i\gamma(1+w)/(1-w)$. Jensen's formula for concentric circles bounds the mean of $-\log|a_T|^2$ by its value at the center. This also follows from subharmonicity of $\log|a_T|$. The integrand is nonnegative, so Fatou's lemma at the boundary and the change of variables to the real axis yield
$$
 \int_{\mathbb R}\frac{\gamma^2}{k^2+\gamma^2}
       [-\log|a_T(k)|^2]\,dk
 \le -2\pi\gamma\log(1-M_f/(2\gamma)).
$$
Taking $\gamma\to\infty$ by monotone convergence proves
$$
 \boxed{\displaystyle\int_{\mathbb R}-\log |a_T(k)|^2\,dk\le\pi M_f .}
$$

No assumption that the analytic amplitude is zero-free is needed. In a finite-band physical model the differential equation can be continued mathematically to all real $k$ for this argument. Because the integrand is nonnegative, the same upper bound holds for every subinterval, without physically adding any modes.

## 2. From survival to produced energy

Use a local electric axis fixed over time at each spatial point. Take a massive Dirac field in a local homogeneous approximation, with no spatial motion between regions, no magnetic force in the spinor equation, no interactions among spinors and no resets. In the notation of the [earlier Dirac calculation](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_FIRST_SCREENING_20261212/spin.md), each of two Pauli blocks has $h=\ell\mp i\mu\alpha$, where $\ell$ is transverse momentum, $\mu$ is constant, and $0<\alpha\le1$. Put $m_*\ge\mu$. Impulse is the conformal integral of the longitudinal electric field. At one point call its terminal magnitude $I$. Reverse the longitudinal axis and interchange spinor components if necessary so the terminal impulse is $+I$. This only relabels a symmetric momentum cylinder.

For a block, start in the negative instantaneous eigenstate and test in the positive instantaneous eigenstate at $T$. Write the corresponding amplitude as $\beta$. Use $k=-x$ in the interior of the crossed interval,
$$
 \delta I\le x\le(1-\delta)I,\qquad
 0<\delta<1/2,\qquad L=(1-2\delta)I.
$$
The longitudinal momenta at the two ends are $-x$ and $I-x$. Thus both the initial negative and the final positive eigenvector are close to the upper coordinate axis when these distances are large. Choosing phases to minimize distance, the first differs from the upper unit vector by at most $\sqrt{\ell^2+m_*^2}/(2x)$. Indeed the tilt of the Hamiltonian axis is at most $\arctan(\sqrt{\ell^2+m_*^2}/x)$ and the spinor angle is half this. The second estimate replaces $x$ by $I-x$. Unitarity gives
$$
 \big||\beta|-|a_T(-x)|\big|\le
 b(x)=\frac{\sqrt{\ell^2+m_*^2}}2\left(\frac1x+\frac1{I-x}\right).
$$
These are endpoint comparisons only. They hold regardless of the number of earlier changes of sign of $k+A$.

The arithmetic mean dominates the geometric mean of $(I-x)|a_T(-x)|^2$ on this interval. The geometric mean of $I-x$ is at least $L/\mathrm e$, by moving the lower distance down to 0. The logarithmic integral therefore gives
$$
 \int_{\delta I}^{(1-\delta)I}(I-x)|a_T(-x)|^2\,dx
 \ge \frac{L^2}{\mathrm e}\exp[-\pi T(\ell^2+m_*^2)/L] .
$$
Meanwhile $(u+v)^2\le2(u^2+v^2)$, followed by reflection $x\mapsto I-x$ in the second term, gives
$$
 \int_{\delta I}^{(1-\delta)I}(I-x)b(x)^2\,dx
 \le\frac{\ell^2+m_*^2}{2}\left(\frac1\delta-\frac1{1-\delta}\right).
$$
When $I=0$, assign the interval zero measure and the first lower bound zero.

For canonical labels $|k|\le K$, $0\le\ell\le V$, take the measure $d\nu=q^2\ell\,d\ell\,dk/(4\pi^2)$ per spin, including the normalized volume average. The azimuth has been integrated out. The comoving excitation energy above the instantaneous filled negative states is $D=\int 2\omega|\beta|^2d\nu$, where $\omega=\sqrt{(k+A)^2+\ell^2+\mu^2\alpha^2}$. This is an endpoint convention in the finite model. For constant asymptotic Hamiltonians before and after a pulse, it gives the in-to-out energy. In a time-dependent field it need not equal the energy in freely escaping particles.

Suppose $I\le K$ everywhere and $T\le T_*$. Let $R^2=\langle I^2\rangle$ and $s_*=(1-2\delta)R$. Choose any $0<U\le V$. At fixed $\ell$, $w\mapsto w\exp(-c/\sqrt w)$ is convex for $c\ge0$, extended continuously to zero. Its derivative $(1+c/(2\sqrt w))\exp(-c/\sqrt w)$ is increasing. Spatial Jensen applied to $w=L^2$ and $c=\pi T_*(\ell^2+m_*^2)$ gives the same integral lower bound with $L$ replaced by $s_*$ and $T$ by $T_*$. Integrate both estimates over $0\le\ell\le U$ and both spins. With $\omega\ge I-x$, the reverse triangle inequality for the norm with weight $2(I-x)d\nu$ now gives
$$
 \boxed{\displaystyle
 D\ge(\sqrt{\mathcal G}-\sqrt{\mathcal E})_+^2,}
$$
$$
 \mathcal G=\frac{q^2 s_*^3}{2\pi^3\mathrm e T_*}
 e^{-\pi T_*m_*^2/s_*}\big(1-e^{-\pi T_* U^2/s_*}\big),\qquad
 \mathcal E=\frac{q^2 U^2(m_*^2+U^2)}{4\pi^2\delta}.
$$
Here $(v)_+=\max(v,0)$ and $\mathcal G=0$ when $s_*=0$. Extra modes outside the test interval contribute nonnegative final energy. Their current can be of either sign. All retained modes are counted in the work equation below.

## 3. A current that pays the quantum energy cost

Use [the archived shell parameters and mode equations](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) with the following charged sector. At each position let $P$ be the fixed row mapping the mode vector $y$ to an electric scalar along the local line. Let $\langle P^\top P\rangle=\mathrm{Id}$, and use normalized volume or a finite weighted set of regions. With modal impulse $\mathbf A$ and local impulse $A=P\mathbf A$ use
$$
 \mathbf A'=y,\quad x_n'=c_n y_n,\quad
 y_n'=(g-c_n)x_n-\langle P^\top j\rangle_n,\quad
 c_n=\frac{n}{a_0\lambda},\qquad g=\frac{B\alpha u}{\lambda}.
$$
The index $n$ denotes signed curl. Initial data at first contact have $|x(0)|^2\le10^{-35}$, $\mathbf A(0)=y(0)=0$ and $D(0)=0$. Write $s=\lambda t$, $\alpha=a/a_0$ and $d\eta=ds/\alpha$ with proper time $t$, shell radius $a$, initial radius $a_0$ and scalar velocity $u=\dot\phi$. The normalization has $q=.303$, $.28611<\mu<.28612$, $\epsilon=2\times10^{-25}$, $452540941<\lambda<452540942$, $0<B<5201360000$.

For spin sign $\sigma$ write $\mathbf h=(\ell,\sigma\mu\alpha,k+A)$, $\mathbf n=\mathbf h/\omega$ and let $\mathbf v$ be the unit Bloch vector of the initially negative state evolved by $\mathbf v'=2\mathbf h\times\mathbf v$. Then
$$
 p=|\beta|^2=(1+\mathbf n\cdot\mathbf v)/2,\qquad
 d(2\omega p)=d(\omega+\mathbf h\cdot\mathbf v)
 =(\mathbf n+\mathbf v)\cdot d\mathbf h.
$$
Take $j$ to integrate $(\mathbf n+\mathbf v)_3$ over both spins and the full local cylinder. Let $M$ integrate $\sigma\mu(\mathbf n+\mathbf v)_2$ over the same labels and average over space. These prescriptions include the derivatives of the instantaneous energy subtraction. Therefore
$$
 D'=y\cdot\langle P^\top j\rangle+M\alpha',\qquad
 Q=\tfrac12(|x|^2+|y|^2)+D,\qquad Q'=g\,x\cdot y+M\alpha'.
$$
This is an explicit finite model in a fixed initial canonical momentum convention. It has no ultraviolet limit asserted here. Instantaneous vacuum subtraction alone does not establish a renormalized stress tensor or a physical current in continuum QED.

Since $|\mathbf n+\mathbf v|=2\sqrt p$, Cauchy–Schwarz gives
$$
 |M|\le\sqrt{2\mu^2 D\int\frac{d\nu}{\omega}} .
$$
Use $K\le10^{20}$, $.3\le V\le100$ and $\alpha>.9999$. At fixed transverse momentum the symmetric decreasing integrand is maximized in integral by centering the $k$ interval at zero kinetic momentum. Hence, summing both spins,
$$
 \int\frac{d\nu}{\omega}\le \frac{q^2 V^2}{2\pi^2}
 \operatorname{arsinh}(K/.28)
 <\frac{50q^2 V^2}{2\pi^2},\qquad |M|\le20\sqrt D .
$$

## 4. Shell bounds allowing either sign of the mass term

For reuse, let $|M|\le C\sqrt D$ with **any** $C\le8\times10^8$, retaining the equations for $Q'$ and $x'$ above, $D\ge0$ and the same initial energy. Use the [archived shell equations and linearly interpolated incident amplitudes](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/excursion.md) for both signals at both resolutions. A signed mass term requires an additional error allowance.

Work by continuity through $t=.002$, provisionally assuming $-.03<H<0$, $|u|<.168$, $|\phi|<.0004$, $r<2\times10^{-13}$. Here $H=\dot a/a$. Then $.9999<\alpha\le1$, $4.69<a<4.71$, $\eta<T_*=906000$ and
$$
 r=\epsilon Q/\alpha^4,\qquad
 |\mathcal T|=|\epsilon M/\alpha^3|
 \le C\sqrt{\epsilon r}/\alpha<2\times10^{-10}.
$$
Write $E=V(\phi)+u^2/2+r$ with the archived scalar potential, nonnegative in this box. Let $F=j_{\rm in}^2$, $P_r=(j_{\rm in}-b_s u)^2$ be incident and reflected flux. The energy balance from the field work and scalar equation reads
$$
 \dot E=F-P_r-H(3u^2+4r-\mathcal T).
$$
The knot enclosure in [previous/excursion.py](previous/excursion.py) gives $\int Fdt<.01313$. Because $0\le3u^2+4r\le6E$, the running maximum of $E+\int P_rdt$ is at most
$$
 \frac{2\times10^{-60}+.01313+.03\cdot.002\cdot2\times10^{-10}}
      {1-.18\cdot.002}<.0132 .
$$
Hence the scalar bounds are strict and $|g|<1.87$. The residual $\Delta=H^2+a^{-2}-E(2+E)-m_g/a^4$ is constant by the shell equations with gap mass $m_g$ and $|\Delta|<10^{-12}$ at contact. Using it to eliminate $m_g$ gives
$$
 \dot H=-a^{-2}-2H^2+2E(2+E)+2\Delta
 -(1+E)(3u^2+4r-\mathcal T)-F-P_r<.009 .
$$
The initial value is between $-.000046$ and $-.000045$, so $H<0$. The lower bound $H>-.03$ follows by integrating with $\int (F+P_r)dt<.0264$ and the same boxes.

In the scalar equation $|-3Hu-\epsilon B x\cdot y/\alpha^4|\le3|Hu|+Br<.02$ and $|Hu|<.006$. This justifies reusing the knot-by-knot scalar enclosure and downward variation estimate in the archived checker. Those parts depend only on these error allowances, the scalar boxes and the archived forcing. Specifically they enclose $2b_sj_{\rm in}-b_s^2u-V_\phi$ with the $.02$ allowance on each full or partial segment and sum upper bounds for $(\max(0,-\dot u)+.006)B/\lambda$ integrated in $t$. Since $g(0)=0$, this gives
$$
 V_-g<.102,\qquad V_+g=g(T)+V_-g<1.98
$$
for the downward and upward variations on any prefix. The same enclosures give $u>.118$ from $s=300000$ through $t=.002$ and $.000209<\phi(.002)<.000272$ once the density bootstrap closes. The earlier checker's classical production law and positive trace assumption play no role in these knot estimates.

## 5. A first excursion would exceed the total work budget

Define $W=x(0)\cdot\mathbf A+\frac12\sum_n c_n\mathbf A_n^2$. Then $W'=x\cdot y$. Integration by parts gives
$$
 \int_0^T g\,dW=\int_0^T[W(T)-W(\eta)]\,dg(\eta)
 \le 1.98(\max W-\min W),
$$
since the positive variation is multiplied by at most $W(T)-\min W$ and the negative variation by at most $\max W-W(T)$. Let $N$ be the sum of the largest positive curl and the magnitude of the most negative curl, taking an absent sign as zero. Until the first hit of $|\mathbf A|=R$, use $|c_n|\le5.65\times10^{-9}|n|/12$, $X_0=3.17\times10^{-18}>|x(0)|$ and monotonicity of $\alpha$ to obtain
$$
 \begin{aligned}
 B_R&=5.01\times10^{-36}
 +1.98\left(2X_0R+\frac{5.65\times10^{-9} N R^2}{24}\right),\\
 Q_{\max}&\le B_R+10^{-4}C\sqrt{Q_{\max}}.
 \end{aligned}
$$
Here $Q_{\max}$ is the running maximum, and $10^{-4}$ bounds the variation of $\alpha$. For the cylinder $C=20$, $.002\sqrt{Q_{\max}}\le.001(Q_{\max}+1)$, hence $Q_{\max}\le(B_R+.001)/.999$.

Require $\|P\|_\infty R\le K$ with the essential supremum of the row norm. At a first hit the local impulse $I=|P\mathbf A|$ then fits the cylinder and its RMS equals $R$ by normalization. With $U=.3$, $\delta=.003$, $m_*=.28612$, the cost in Section 2 exceeds the entire budget for each row. This contradicts $D\le Q$ and excludes that hit. The same upper budget bounds $r$ strictly below the provisional cap, so no first exit can occur. The energy columns below show conservative rounded estimates from the checker. Each density limit is rounded upward and verified separately.

| Upper limit on $N$ | Trial $R$ | Lower cost $D$ at hit | Upper budget $Q_{\max}$ | Density bound $r$ |
|---:|---:|---:|---:|---:|
| 3 | 26274 | 1.13285 | .96730 | $2\times10^{-25}$ |
| 12 | 29898 | 5.48 | 5.01 | $1.01\times10^{-24}$ |
| 24 | 32616 | 14.1827 | 11.9137 | $2.4\times10^{-24}$ |
| 1024 | 57078 | 1741.16 | 1556.60 | $3.2\times10^{-22}$ |
| 2900 | 71574 | 7798.83 | 6931.80 | $1.4\times10^{-21}$ |
| 20000 | 127746 | 167909 | 152287 | $3.1\times10^{-20}$ |

For $N=12$, $\mathcal G>6$, $\mathcal E<.0121$, and the sharper arithmetic check gives $D>5.48$ against $Q_{\max}<5.01$. The density stays below $1.45\times10^{-22}$ times scalar kinetic density throughout the late interval. For $K=10^6$ all profiles of row norm at most 33 satisfy the cutoff condition on this row. Examples include two equal regions with rows $(1,\pm1)$ and the single smooth mode 12 of maximum magnitude $\sqrt{11}$. Each row requires the local direction to stay fixed for the entire evolution, with freely changing sign and magnitude. No conclusion on a rotating local field follows from these rows alone.

Run the following commands with the archived inputs present.

    python -I -B previous/excursion.py
    python -I -B scattering.py

[The new checker](scattering.py) uses rational arithmetic, integer bounds on square roots, a positive Taylor sum for a lower bound on a growing exponential and downward squaring of $(1-v/2^{20})^{2^{20}}$ for a lower bound on $e^{-v}$. The tests apply to the continuous equations with the stated finite bands. A cutoff change, spatial transport or a different definition of charged energy and current requires rechecking the work and mass estimates.
