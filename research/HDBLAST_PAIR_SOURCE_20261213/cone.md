# A quantum energy limit for the two spherical waves

**For the two mixed profiles, the scalar keeps climbing through both earlier stopping times even if the local electric direction changes and all Dirac phases are preserved.** This is a conditional result for a finite momentum model. It needs no positive rate of fresh births, no restriction on the number of field reversals and no statistical assumption about phases.

The proof uses a small but finite set of positions where the two field directions are almost parallel or antiparallel. At these positions a large impulse would sweep across an enormous interval of longitudinal momenta. The logarithmic scattering inequality limits how completely destructive interference can suppress transitions throughout that interval. Excitations in the remaining volume may return energy to the field.

## 1. Model and scope

Use the [spherical wave and shell conventions](https://github.com/maldonado-research/HDblast/blob/c0154edeb586fdc53ddcbb0115c034c8e57459cb/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md), with either incident signal and either archived resolution. The two positive curl modes have indices 3 and 12. At a uniform volume coordinate $t_h\in[0,1]$ their magnitudes are
$$
 l=\sqrt{2t_h}\ \text{or}\ \sqrt{2(1-t_h)},\qquad
 \beta=\sqrt{11}\,t_h^5 .
$$
The relative phase $\chi$ is uniform on the circle independently of $t_h$. Use axes at each position in which the local momentum impulse is
$$
 F(\eta)=(\beta A_{12}+l\cos\chi\, A_3,\ l\sin\chi\,A_3,\ 0),\quad
 A'=y,\quad A(0)=0.
$$
Time $\eta$ is measured from contact, with $d\eta=ds/\alpha$, $s=\lambda t$ and $\alpha$ the radius relative to contact. Initial electric coefficients vanish and the magnetic seed obeys $|x(0)|^2\le10^{-35}$. All initial magnetic splits are allowed.

Use an independent homogeneous Dirac problem at each position, with a continuous, fixed **canonical** momentum ball $|p|\le K$, $1.5\times10^{10}\le K\le2.5\times10^{10}$ in the parent momentum units. The ball is centered in the gauge $F(0)=0$. Keep all states throughout. For Hermitian Dirac matrices $\Gamma_i$ with anticommutators $2\delta_{ij}I$, set
$$
 H=\boldsymbol\Gamma\cdot(p+F)+\Gamma_4 m,\qquad
 m=\mu\alpha,\quad \mu<.28612,\quad \omega=\sqrt{|p+F|^2+m^2}.
$$
Initially fill the two negative states. Evolve their rank-two projector $C$ by $i C'=[H,C]$. The instantaneous projectors are $P_\pm=(I\pm H/\omega)/2$. With $d\nu=q^2 d^3p/(2\pi)^3$, $q=.303$, the excitation energy, mass derivative and current follow from
$$
 D=\left\langle\int \operatorname{tr} H(C-P_-)\,d\nu\right\rangle
 =\left\langle\int 2\omega\,\operatorname{tr}(P_+ C)\,d\nu\right\rangle,
 \qquad M=\left\langle\int \mu\operatorname{tr}\Gamma_4(C-P_-)\,d\nu\right\rangle .
$$
Angle brackets are normalized volume averages. Use the analogous spatial derivatives $\boldsymbol\Gamma$ for the local current and project by the transpose of the same wave profiles. Unitarity and $\operatorname{tr}(H P_-')=0$ imply $D'=y\cdot\mathcal J+\alpha'M$. Include the magnetic amplitudes in the wave dynamics and scalar work. The local spinors experience only the prescribed electric coupling at their location. This neglects spatial propagation and the magnetic force on the fermions. Use the shell trace $\epsilon M/\alpha^3$ as in the [finite-band model](scattering.md).

This is a regulated local model. The continuum here is in momentum and spatial averaging. It is not the discrete Dirac spectrum of a compact sphere. No removal of a regulator, local constraint solution or identification with a renormalized stress tensor is assumed.

## 2. Upper budget and first hit

Let $Q=(|x|^2+|y|^2)/2+D$ and $T_*=906000$. Writing $w=2\omega\operatorname{tr}(P_+ C)$, the Hilbert–Schmidt inequality gives $|\operatorname{tr}\Gamma_4(C-P_-)|\le2\sqrt{w/\omega}$. The integral of $1/\omega$ over a ball is at most $2\pi K^2$ in unweighted volume. Dropping mass raises the integral, and the intersection of two balls at every layer of $1/|p+F|$ is largest for concentric balls. Hence
$$
 |M|\le(\mu q/\pi)K\sqrt D\le8\times10^8\sqrt D.
$$
This lies within the shell estimates in [scattering.md](scattering.md). Up to a hypothetical first $|A(T)|=R=4\times10^9$ or the deadline $t=.002$, the same estimates bound $Q_{\max}$ over the elapsed interval by
$$
 Q_{\max}\le5.01\times10^{-36}
 +1.98(2X_0 R+5.65\times10^{-9}R^2/2)
 +8\times10^4\sqrt{Q_{\max}},\qquad X_0=3.17\times10^{-18}.
$$
The square-root term allows either sign of the mass work since $1-\alpha<10^{-4}$. The positive root requires $Q_{\max}<1.18\times10^{11}$.

## 3. A band of nearly aligned directions

Choose $a=9.1\times10^{-9}$ radians and condition on angles within $a$ of 0 or $\pi$ modulo $2\pi$. The selected fraction is $f=2a/\pi>5.79\times10^{-9}$. Use $\mathbb E$ for the conditional average. At a hit let $L=|F_1(T)|$. Symmetry cancels the cross term and $\mathbb E l^2=\mathbb E\beta^2=1$. Thus
$$
 \Lambda=(\mathbb E L^2)^{1/2}\ge \sqrt{1-a^2}\,R\ge\gamma=.999999 R .
$$
Also $L\le\sqrt{13}R$ and $|F_2|\le laR$ throughout. These are exact measure estimates for the stated profiles. A coarse quadrature need not sample this angular region.

At each position choose the longitudinal sign along the terminal first component. Use $k=-x$ with $\delta L\le x\le(1-\delta)L$, $\delta=.002$, and a transverse vector $p_\perp$ of length $u\le U=140$. Both signs of $F_1(T)$ are covered. If $L=0$ count nothing. The cylinder is inside the retained ball since $13R^2+U^2<K^2$.

## 4. A matrix scattering estimate

Split the four components by $\Gamma_1=\pm1$. Removing the longitudinal gauge phase and a scalar free phase gives
$$
 a_+'=-i V b_-,\qquad b_-'=2ik b_--i V^\dagger a_+,\qquad
 VV^\dagger=V^\dagger V=(m^2+|p_\perp+F_\perp|^2)I_2 .
$$
For either orthonormal initial spin $z$ in the plus subspace take $(a_+,b_-)(0)=(z,0)$ and $a_z(k)=z^\dagger a_+(T)$. As in [the scalar proof](scattering.md), the total squared norm has derivative $-4\operatorname{Im}k\,|b_-|^2$. With the operator norm of $V$ the same convolution estimate and disk argument give
$$
 \int_{\mathbb R}-\log |a_z(k)|^2\,dk
 \le \pi\int_0^T(m^2+|p_\perp+F_\perp|^2)d\eta .
$$
This uses a mathematical continuation to all $k$ for the specified history. The lower estimate counts only the retained cylinder. It does not require decoupled spin channels.

Let $S=(1-2\delta)L$ and $b=\mu^2+l^2\sin^2\chi\,R^2$. The geometric mean of $L-x$ on the trimmed interval is at least $L/\mathrm e$, since trimming symmetrically raises the mean of its logarithm. Apply Jensen to $(L-x)|a_z|^2$ over $x$ and the transverse azimuth. The term linear in $p_\perp$ averages to zero. Thus its integral in $x$ averaged over azimuth is at least
$$
 (SL/\mathrm e)\exp[-\pi T_* (u^2+b)/S].
$$
This step uses the logarithm before the azimuth average. There is no phase averaging of the quantum state.

Average this expression next in position. Weight by $L^2/\Lambda^2$ and apply Jensen to the exponential. Cauchy–Schwarz gives $\mathbb E[L(u^2+b)]\le\Lambda(u^2+b_*)$ where
$$
 b_*=\mu^2+\sqrt{4/15}\,a^2 R^2 .
$$
Here we use $\mathbb E l^4=4/3$ and $\mathbb E\sin^4\chi\le a^4/5$. Replace $\Lambda$ by its lower bound $\gamma$ and put $s_0=(1-2\delta)\gamma$. Integrating over the transverse disk and counting both diagonal amplitudes with weight $2(L-x)d\nu$ gives conditional squared norm at least
$$
 G=\frac{q^2\gamma s_0^2}{2\pi^3\mathrm e T_*}
 e^{-\pi T_* b_*/s_0}\left(1-e^{-\pi T_*U^2/s_0}\right).
$$

## 5. Endpoint projectors and contradiction

For either endpoint the distance in operator norm of the physical projector from the plus longitudinal subspace is at most $\rho/(2d)$, with longitudinal distance $d=x$ or $L-x$ and $\rho^2=\mu^2+(U+\sqrt2 aR)^2$. This follows by squaring the difference of the Clifford projectors. The plus subspace corresponds to the **negative** level initially and the **positive** level finally. Projecting the propagator at both ends changes each diagonal matrix element in modulus by at most $\rho(1/x+1/(L-x))/2$ by the triangle inequality. The squared error integrated in $x$ with weight $L-x$ is at most $\rho^2/(2\delta)$, using symmetry in $x$ and $L-x$ after squaring.

The sum of squared physical diagonal elements is bounded above by the full transition Hilbert–Schmidt norm squared. The actual terminal energy weight uses $\omega\ge L-x$. The triangle inequality in the combined amplitude norm therefore gives
$$
 D(T)\ge f\,(\sqrt G-\sqrt{\mathcal E})_+^2,\qquad
 \mathcal E=\frac{q^2U^2\rho^2}{4\pi^2\delta}.
$$
The [rational check](cone.py) gives $D(T)>1.34\times10^{11}$, contradicting $Q_{\max}<1.18\times10^{11}$. The hit cannot occur. The upper budget consequently holds through the deadline. In shell units,
$$
 r=\epsilon Q/\alpha^4<2.37\times10^{-14},\qquad
 u_{\rm scalar}>.118\quad (300000\le s\le .002\lambda).
$$
The density bound holds from contact. In the later interval the density is below $3.4\times10^{-12}$ of the scalar kinetic density. The density ceiling is conservative. The impulse and momentum cutoffs are proof parameters. They should not be interpreted as particle energies inferred from the numerical runs.

The argument relies on a continuum of nearly parallel or antiparallel sites for **two specific profiles**. More modes can remove this alignment, and motion can carry charges away from those sites. The [invariant-rate result](proper.md) addresses different hypotheses. The two proofs cannot be combined into a theorem for a transported quantum field.
