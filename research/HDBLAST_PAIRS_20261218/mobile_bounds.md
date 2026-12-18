# Mobile daughters can close both internal exits

HDblast · 15 December 2026 · Preliminary mathematical note · [Exact scalar checks](mobile_bounds.py)

**Result.** Give the daughter pair at each donor a discrete relative coordinate. In the model below, hopping $J\ge0.0615$ rules out escape along either internal environment chain for incoming source energies $4.999\le E\le5.001$, at every gap between the two slabs. A uniform exponential tail bound holds at all times. The sufficient condition includes $J=0.062$ and $J=0.08$.

This tests a modeling assumption. In the fixed-daughter example a conversion can make the source more tightly bound, paying for a propagating chain excitation. Motion of the daughters changes the binding threshold. Even motion with a kinetic spectrum starting at zero can reduce the binding, since conversion takes place at the first relative site.

The bound concerns propagation to large **environment** indices. It leaves open daughter production, propagation to large daughter separations, temporary environment excitation and escape of the source in ordinary space. The model has prepared donors and no expansion or thermalization criterion.

## Hamiltonian and incoming states

Let the moving source have coordinate $x\in\mathbb R$, kinetic energy $T=-\partial_x^2/20$ and mass 10. Label the two intervals $A=[0,L]$ and $B=[L+d,2L+d]$ with $L=9.7$ and $d\ge0$. Their indicators $\chi_i$ have disjoint supports up to sets of measure zero.

Each donor has space $\mathbb C|D\rangle\oplus\ell^2(\{1,2,\ldots\})$. The state $D$ is the unconverted donor. Site $m\ge1$ describes a converted pair at relative coordinate $m$. The Dirichlet half-line shift is $S|m\rangle=|m+1\rangle$, with $S^*|1\rangle=0$. Put

$$
\delta=1/8,\qquad K_J=J(2I-S-S^*),\qquad
b_J=0\oplus(K_J-\delta I),\qquad
X=|D\rangle\langle1|+|1\rangle\langle D|.
$$

Each donor also has a separate environment on $n=0,1,\ldots$ with unit bonds and diagonal $(1/8,65/8,65/8,\ldots)$. Write its operator as $h$ and let $R=2|0\rangle\langle0|-I$. Its ground state has entries $\sqrt{63/64}(-1/8)^n$, energy zero and the continuum starts at $49/8$. Positivity follows from the quadratic form $8\sum_{n\ge0}|u_{n+1}+u_n/8|^2$.

Use identical $J$ and unit conversion strengths. The total Hamiltonian is

$$
 H=T+b_{J,A}+b_{J,B}+h_A+h_B+\chi_A X_A R_A+\chi_B X_B R_B .
$$

All internal operators are bounded for fixed finite $J$, so the domain is the kinetic domain and $H$ is bounded below. The daughter coordinate $m$ and environment coordinate $n$ are distinct throughout. The coupling includes conversion and its inverse. At $J=0$ the initially accessible donor subspace is just $D,1$, giving the fixed-daughter version. The new hopping is a modeling choice.

The proof applies to the spectral subspace of $H$ below or at $E_+=5.001$. This includes the incoming scattering packet with both donors unconverted and both environments in their ground states, even for a flat incident energy density on $[4.999,5.001]$. To see this, take the free Hamiltonian with both conversion terms removed. For smooth incident momentum amplitudes supported in a compact interval of positive momenta, free propagation on the two finite slabs decays faster than any inverse power at large negative times by nonstationary phase. The internal free state is stationary. The norm of the conversion term applied to the free packet is time integrable there. Integrating the derivative of the interacting backward evolution composed with the free forward evolution gives the incoming wave operator on these states. Its isometry and time-translation intertwining extend by density to the flat packet, preserving its spectral support. No outgoing completeness assumption is needed. A source prepared at a finite time by hand would need its own spectral support check.

## The active internal state

Fix one of the three hopping values in the table below. For either sign $\sigma=\pm1$, $b_J+\sigma X$ has exactly one level below $-\delta$. Write it as $-C$. With donor amplitude one, the relative sequence is $-\sigma C r^{m-1}$, where

$$
 r=JC,\qquad C(C-\delta)=(1-JC)^2,\qquad C>\delta,\quad 0<r<1 .
$$

Substitution in the donor, first-site and interior equations verifies the state. The quadratic $(1-J^2)C^2+(2J-\delta)C-1$ has exactly one positive root for these values of $J$. The checks enclose it strictly between 0.985 and the listed upper bound. A second negative direction below $-\delta$ would yield a nonzero combination with vanishing donor component, contradicting $K_J\ge0$. In the normalized state the daughter probability is

$$
 p=\frac{C^2}{1-r^2+C^2}.
$$

## What remains when chain A is far from its endpoint

At every site $n_A\ge1$ the diagonal block of $H$ in that coordinate is $65/8+K$ with

$$
 K=T+b_{J,A}+b_{J,B}+h_B-\chi_A X_A+\chi_B X_B R_B .
$$

The two blocks linking adjacent $n_A$ sites are identities. The main estimate is

$$
 K\ \ge\ -C-\delta+\varepsilon,\qquad \varepsilon=0.00391 .
$$

Reflection and exchange give the same estimate at the other chain. The elementary pointwise floor $-C-\delta$ by itself would fail to close the channels at $J=0.062$. The improvement uses the limited overlap of the internal states that achieve low energy in the two slabs.

### An overlap bound

Drop the nonnegative term $h_B$ for this comparison. On slab $i$, let $P_i$ project onto the active bound state at $-C$ and the inactive donor's daughter kinetic subspace $K_J\le\delta$. The inactive projection annihilates $D$. For B active, take the bound-state projection separately on the two sign sectors of $R_B$. Dropping $h_B$ before this step avoids any commutation assumption. After adding $C+\delta$ to the internal potential, it is bounded below by $\delta(I-P_i)$. Indeed, leaving the active level costs at least $C-\delta>\delta$. Outside the selected inactive subspace the inactive energy is at least zero. In the free gap and exteriors the shifted floor is $C-\delta$, since each freely moving pair can have energy as low as $-\delta$.

The sine transform diagonalizes $K_J$ with energy $2J(1-\cos k)$ for $0<k<\pi$. The squared norm of the bound state's component in the restricted daughter subspace is

$$
 p_* = p(1-r^2)\frac{2}{\pi}
 \int_0^{k_*}\frac{\sin^2 k}{(1-2r\cos k+r^2)^2}\,dk,
 \qquad k_*=\arccos\left(1-\frac{\delta}{2J}\right).
$$

This follows by summing $\sum_{m\ge1}r^{m-1}\sin(mk)$. In all three cases $p_*<0.35$. To verify the bound, replace the denominator by $(1-r)^4$ and $1-r^2$ by one. If $2J\ge\delta$, the normalized sine integral without its denominator is at most $1/2$. Otherwise $k_*<\pi/2+0.017$ by $\sin t\ge t-t^3/6$ at $t=0.017$, and the integral is bounded by $1/2+0.034/\pi$.

Let $Q_i$ project donor $i$ onto its restricted daughter subspace. For $u\in\operatorname{ran}P_A$ and $v\in\operatorname{ran}P_B$, their inner product equals that of $Q_AQ_Bu$ and $Q_AQ_Bv$ because $Q_Bu=u$ and $Q_Av=v$. Each projected norm is at most $\sqrt{p_*}$ times the initial norm. The sign sectors of $R_B$ are orthogonal and give the same bound. Therefore $|\langle u,v\rangle|\le p_*\|u\|\|v\|$. Applying this to the addition map $(u,v)\mapsto u+v$ gives

$$
 P_A+P_B\le(1+p_*)I < 1.35 I .
$$

### The spatial comparison

Consider the form of $20(K+C+\delta-\varepsilon)$. Put

$$
 q=\sqrt{20\varepsilon},\quad a=\sqrt{20(\delta-\varepsilon)},\quad
 k=\sqrt{20(C-\delta-\varepsilon)}.
$$

Each exterior costs at least $k$ times the squared norm of the adjacent trace by completing the square. A slab now has lower potentials $-q^2$ on $P_i$ and $a^2$ on its complement. Work from the exterior face toward the gap and hold the inner trace fixed. On $P_i$ the solution with exterior Robin penalty $k$ is proportional to $\sin(qx+\arctan(q/k))$. The phase at the inner face is less than $\pi$, so the form on fluctuations vanishing there is positive. The minimized trace penalty is $q\cot(qL+\arctan(q/k))$. On the complement, even dropping the exterior penalty gives $a\tanh(aL)$. Thus each slab plus exterior costs at least the form on its inner trace with matrix

$$
 D_i=1.55I-2.293P_i .
$$

The gap costs at least the form with potential $k^2$. Given an initial trace penalty $c$ in either eigenspace of $D_A$, minimizing over the gap at fixed right trace gives

$$
 \frac{c+k\tanh(kd)}{1+(c/k)\tanh(kd)} .
$$

This follows from the solution of $y''=k^2 y$ with $y'(0)=c y(0)$. The zero-right-trace cost is positive for $|c|<k$. The displayed expression is nondecreasing with distance and equals $c$ at contact. It follows that the combined cost is nonnegative, because

$$
 D_A+D_B\ge(3.10-2.293\times1.35)I=0.00445I .
$$

This proves the estimate on $K$. It refers to a comparison penalty, without implying monotonicity of physical probabilities in $d$.

The scalar checks use $q<0.27965$, $k>4.13$ and $a>1.556$. The phase is below $\pi-0.361$ since $\arctan(q/k)\le q/k$. Consequently the first trace penalty is greater than $-0.27965/(0.361+0.361^3/3)>-0.743$, by $\tan t\ge t+t^3/3$ for $0\le t<\pi/2$. The second penalty exceeds $1.55$ since $\tanh(aL)>0.999$. The free region bound uses the energy $-2\delta$ of two freely moving pairs.

## A bound in the full spectral subspace

At any one of the reference values $J_0$ in the table, define the positive margin

$$
 \eta=49/8-C(J_0)-\delta+\varepsilon-E_+ .
$$

For every $J\ge J_0$ the same lower estimate on $K$ holds by positivity of both daughter kinetic terms in $K(J)-K(J_0)$. This step avoids needing a discrete active level for arbitrarily large hopping. In particular $65/8+K\ge E_++2+\eta$.

Let $\mathcal M=\mathbf{1}_{(-\infty,E_+]}(H)\mathcal H$, with $B$ now denoting the bounded self-adjoint restriction of $H$ to $\mathcal M$. For $n\ge0$ write $Y_n$ for taking the A environment component at $n$ on this subspace. Each map has norm at most one. Its range is in the kinetic domain, since $H$ is bounded on $\mathcal M$ and differs from the kinetic operator by a bounded operator. Reading the exact equation at $n\ge1$ gives a Sylvester equation with $D=65/8+K$,

$$
 DY_n-Y_nB=-Y_{n-1}-Y_{n+1}.
$$

Differentiate $e^{-tD}Y_ne^{tB}$ strongly and integrate from zero to infinity. The product tends to zero in norm by the spectral gap, and the derivative is bounded in norm by $e^{-(2+\eta)t}(\|Y_{n-1}\|+\|Y_{n+1}\|)$. Hence

$$
 (2+\eta)\|Y_n\|\le\|Y_{n-1}\|+\|Y_{n+1}\| .
$$

Let $z=\exp[-\operatorname{arcosh}(1+\eta/2)]$. On sites zero through $M$ compare the norm sequence with $z^n+z^{M-n}$. The comparison sequence satisfies equality in the recursion and dominates both endpoint values. A positive interior maximum of the difference is impossible because $2+\eta>2$. Sending $M$ to infinity yields $\|Y_n\|\le z^n$.

Exchange the chains for the identical second bound. The subspace is invariant under time evolution. For any normalized state in it and any positive integer $N$,

$$
 \sup_{t\in\mathbb R}\Pr_t(n_A\ge N\text{ or }n_B\ge N)
 \le \frac{2z^{2N}}{1-z^2}.
$$

This uniform tail tends to zero, ruling out persistent escape in either environment coordinate. It does not require a completeness theorem or an assumption that the probabilities in the two chains factorize.

| Minimum $J$ | Upper bound on $C$ at this minimum | Lower bound on $\eta$ | Upper bound on $z$ | $N$ sufficient for the two-chain tail below $10^{-6}$ |
|---:|---:|---:|---:|---:|
| 0.0615 | 1.002901 | 0.000009 | 0.99701 | 3278 |
| 0.062 | 1.002430 | 0.000480 | 0.97833 | 404 |
| 0.08 | 0.985760 | 0.017150 | 0.87734 | 62 |

The last column comes from a geometric series and need not be optimal. It does not estimate the error of substituting finite chains in the dynamics.

## Reproduction and interpretation

Run `python3 -I -B mobile_bounds.py` in this folder. It checks the scalar inequalities using exact fractions, including the three quadratic brackets, overlap estimates, trace bounds, energy margins and tail estimates. For a proposed upper ratio $z_0<1$ it checks $z_0+1/z_0<2+\eta_{\rm lower}$. The proof of the operator inequalities is given above. The script is an arithmetic check, with no numerical scattering calculation.

The smallest tabulated hopping is a sufficient bound. No claim is made of a sharp transition there, of nonzero escape for smaller positive hopping, or of monotonicity of escape probabilities. The location of the conversion coupling at the first daughter site is essential to the active-level equation. A different dispersion or a more extended coupling would require a new test. The next physical question is how much outgoing flux instead goes into freely separating daughters. The confinement bound alone does not answer that question.
