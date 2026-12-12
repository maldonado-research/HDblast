# Following a spinor through two electric passages

**At a single momentum, quantum interference can nearly erase or double the phase-averaged occupation.** On these two prescribed histories the predicted interference pattern shifts substantially under time-step refinement. The phase average changes much less. For one narrow interval of momenta on each history we also get a conditional bound on the averaging error.

The responding fields used the dephased creation law. Here they are held fixed while independent Dirac spinors pass through them. This tests the law on its own background. The spinors do not source a new electric field. The calculation does not establish a quantum current, a decoherence mechanism or an integrated particle yield.

## Selected modes and observations

The [kinetic traces](traces.py) give absolute particle time $s$, momentum gain $A$, radius ratio $\alpha$ and comoving electric field $y$. We use the three occupied longitudinal labels $k$ from the original birth array nearest 800, 900 and 1000 for each pulse, transverse momentum $\ell=0,0.08$ and both spin blocks. We keep these labels fixed when halving the step from 12 to 6. All six longitudinal labels are traversed twice.

For each passage let $p_i$ denote the transition probability between opposite adiabatic levels. Starting on the negative level, a spinor can end on the positive level by changing levels on either passage. With a uniform average over their relative phase, the probabilities add to

$$
 M=p_1(1-p_2)+(1-p_1)p_2.
$$

The change from the original occupation is $p_2(1-2p_1)$. Ignoring blocking would raise $M$ by $2p_1p_2$, less than 0.016% of $M$ in this sample. Retaining the phase instead gives interference amplitude $2\sqrt{p_1p_2(1-p_1)(1-p_2)}$, between 94% and 100% of $M$. Thus the effect of phase can be much larger than the blocking correction.

The table gives numerical values for $\ell=0$ and the positive sign of the mass matrix. The two right columns use the mean from their respective history. The coherent entries illustrate sensitivity to the chosen interpolant.

| Pulse | $k$ rounded | $M$ at step 12 | $P/M$ at step 12 | $P/M$ at step 6 |
|---|---:|---:|---:|---:|
| 0 | 799.822691 | 0.00034750 | 0.189 | 0.756 |
| 0 | 899.900003 | 0.00013443 | 1.281 | 0.490 |
| 0 | 1000.072014 | 0.00001722 | 1.890 | 0.797 |
| 1 | 799.972832 | 0.00034686 | 1.041 | 0.050 |
| 1 | 899.841510 | 0.00013602 | 0.291 | 0.137 |
| 1 | 999.986328 | 0.00001774 | 1.249 | 1.962 |

Across the 24 signed modes the change in $M$ is below $7.25\times10^{-6}$ relative. The largest change in coherent $P$ is $1.4482$ times the original $M$. The one-branch dynamical actions are about 31 to 61 million radians and shift by 26 to 33 radians under refinement. Even rounding a label to six decimal places can change the coherent answer. Each single-passage probability differs from the local estimate $\exp[-\pi(\ell^2+\mu^2\alpha_i^2)/|y_i|]$ by less than $3.2\times10^{-6}$ relative using the interpolated field at the crossing. That comparison does not check the intervening phase.

For the labels nearest 900 we sampled one estimated fringe width $\Delta k=\pi/(s_{\rm second}-s_{\rm first})$, where $s_{\rm first},s_{\rm second}$ are the two zeros of $A-k$. The scan uses $\ell=0$, positive sign and step 12. The mean uses the first 16 equally spaced samples and omits the repeated end of the approximate period.

| Pulse | $\Delta k$ | Range of $P/M$ over 17 points | Mean of $P/M$ |
|---|---:|---:|---:|
| 0 | $2.64534\times10^{-5}$ | 0.00616 to 1.99384 | 1.000001 |
| 1 | $2.44867\times10^{-5}$ | 0.00019 to 1.99981 | 0.999989 |

The next occupied numerical label is about 0.32 away in either case. The birth grid cannot directly resolve these fringes. The scan samples neighboring continuum labels on the same prescribed field. Choosing a width close to one period favors cancellation. The independent bound below uses a fixed width of 0.001.

## Finite time propagation

We use $C^2$ cubic splines of $A$ and $\alpha$ with the default not-a-knot end conditions. We take $y=\alpha A'$ so that the field and potential agree exactly for this interpolation. At the recorded times the maximum difference from supplied $y$ is $5.85\times10^{-7}$ or less at step 12 and $1.93\times10^{-7}$ or less at step 6. A prime denotes an $s$ derivative.

Use the same homogeneous electric Dirac blocks as in [Cloud 8](base/spin.md). Let $b=A-k$, $m=\pm\mu$, $\mu=0.28611890789888017$, $h=(\ell,m\alpha,b)$, $w=|h|$, $n=h/w$ and $g=w/\alpha$. With Pauli matrices $\boldsymbol\sigma$ the equation is

$$
 i\psi'=g\,n\cdot\boldsymbol\sigma\,\psi.
$$

Direct complex integration covers $-B$ to $+B$ and then $+B$ to $-B$ in $b$, with $B=6$ and time always increasing. For each endpoint use the following normalized Bloch axis. The same axis specifies the basis throughout the intervening region $b\ge B$.

$$
 u=-\frac{n\times n'}{2g},\qquad
 z=-\frac{n\times u'}{2g},\qquad
 v=n+u+z,\quad r=v/|v|.
$$

Here $u$ is a vector correction local to this derivation. Start with Bloch direction $-r$ at the first outer endpoint and project onto $+r$ at the last. This second-order adiabatic convention specifies a finite measurement. It does not supply an asymptotic in-state or out-state.

Use $\chi_+=(1+r_z,r_x+i r_y)^{\mathsf T}/\sqrt{2(1+r_z)}$ between the passages, with its orthogonal conjugate as the second column. In this frame the diagonal generator is $\operatorname{diag}(\kappa,-\kappa)$ with

$$
 \kappa=g\,n\cdot r+\frac{r_x r_y'-r_y r_x'}{2(1+r_z)}.
$$

The second term is the geometric connection in the stated gauge. Write the spin amplitudes at the end of the first passage as a column $c_1$, and the row mapping the start of the second passage to the final positive level as $c_2$. Set $a=c_{2+}c_{1+}$ and $d=c_{2-}c_{1-}$. The intervening diagonal evolution gives

$$
 P=\left|a e^{-i\Theta}+d e^{i\Theta}\right|^2,\qquad
 \Theta=\int_{s_1}^{s_2}\kappa\,ds,\qquad
 M=|a|^2+|d|^2,
$$

where $s_1,s_2$ are the **inner** endpoints at $b=B$. The archived phases retain both the complex passage amplitudes and the intervening action.

### Controlling transitions between the passages

Since $n\cdot u'=0$, the definitions give $v'-2gn\times v=z'$ exactly. Normalizing projects this residual perpendicular to $r$ and divides by $|v|\ge1$. In a moving spin frame the magnitude of the omitted off-diagonal entry is $|r'-2gn\times r|/2$, as follows from the Bloch precession equation. Variation of constants between unitary propagators gives the operator norm bound

$$
 \delta\le \frac12\int_{s_1}^{s_2}|z'|\,ds .
$$

The induced absolute probability error is at most $2\sqrt P\,\delta+\delta^2$. The largest estimated upper bound on $\delta$ is below $4.7\times10^{-8}$ for the 24 signed modes at either resolution. This addresses only the approximation between windows on the specified spline.

For reproducibility, the script bounds the derivatives piece by piece. The Bernstein coefficients of each cubic and its derivatives enclose their values by convexity. Put $p=-\alpha/(2w^3)$ and $D=h\times h'$, so $u=pD$ and $z=-\alpha h\times u'/(2w^2)$. Use $|w'|\le |h'|$, $|w''|\le |h''|+|h'|^2/w$ and the product rule on $pD$, with $D'=h\times h''$ and $D''=h'\times h''+h\times h'''$. Then

$$
 |z'|\le\frac{|\alpha'|+3\alpha|h'|/w}{2w}|u'|+\frac{\alpha}{2w}|u''|.
$$

The spline's third derivatives are piecewise continuous. Both the basis and its defining corrections are continuous at knots. Floating-point enclosures and numerical solves here are diagnostics, with no interval validation of the source histories.

## A conditional local averaging bound

**For $\ell=0$ and either spin, average uniformly over $k_0\pm0.0005$ around the occupied label nearest 900.** Under the bounds below, the exact coherent finite-window occupation averaged over this interval differs from the average of $M(k)$ by less than **3.5% of that mean**. The assumptions are checked numerically on both histories and both time grids. This is a comparison to the two finite-passage probabilities, independent of the local production formula. It covers one interval, one transverse momentum and a uniform weight.

Let $h_0=0.0005$. First bound the change of each passage matrix with respect to $k$.

* In the two windows, including all shifted endpoints, assume $0.9999<\alpha<1.0001$, $0.026<|A'|<0.028$, $|A''|<1.3\times10^{-6}$ and $|A'''|<10^{-8}$. Bound the first three derivatives of $\alpha$ by $10^{-9}$. At fixed $b$, differentiation with respect to $k$ acts on background functions as $(A')^{-1}d/ds$.
* In the variable $b$ the generator is $h\cdot\boldsymbol\sigma/y$. With $|y|>0.02599$, $|y'|<1.301\times10^{-6}$ and $w\le|b|+0.288$, the integrated generator derivative is at most
$$
 \frac{2B(0.287)10^{-9}}{0.026(0.02599)}
 +\frac{(B^2+2B(0.288))1.301\times10^{-6}}{0.026(0.02599)^2}.
$$
* The edge basis derivative contributes less than 0.01 per endpoint. For detail, at fixed $b=\pm6$ the norms of $\partial_k(h,h',h'')$ separately are below $1.2\times10^{-8},5.1\times10^{-5},4\times10^{-7}$. Applying the product rule to the displayed $p,D$ gives $|\partial_k p|<2\times10^{-10}$, $|\partial_k p'|<7\times10^{-8}$, $|\partial_k D|<0.00032$, $|\partial_k D'|<2.5\times10^{-6}$. Thus $|\partial_k u|<8\times10^{-7}$, $|\partial_k u'|<3.1\times10^{-8}$ and $|\partial_k z|<4\times10^{-9}$. Normalization gives $|\partial_k r|<10^{-6}$. The spinor formulas use the nonsingular pole at either end, with $|r_z|>0.95$.
* By unitarity and variation of constants, including these endpoint terms, the norm of each passage derivative is below $L=3.1$. For the center amplitudes assume $0.0076\le\sqrt{p_i(k_0)}\le0.0091$. Computed values are between 0.0077 and 0.0090. Both spin signs are unitarily equivalent when $\ell=0$.

Put $R=0.0091+L h_0$. Hence $|a|,|d|\le R$, and for $C(k)=2a d^*$ we have $|C|\le C_0=2R^2$ and $|\partial_k C|\le C_1=4LR(1+R)$. Since $|\partial_k M|\le4LR$ and the mean distance to $k_0$ is $h_0/2$,

$$
 \langle M\rangle\ge2(0.0076)^2[1-(0.0091)^2]-2LR h_0>8.24\times10^{-5}.
$$

Now consider only the leading phase $\Phi=2\int_{s_1}^{s_2}g\,ds$. Its derivative has one sign, including the moving endpoints,

$$
 \tfrac12\partial_k\Phi=-\int_{s_1}^{s_2}\frac b{\alpha w}\,ds
       +\frac{g(s_2)}{A'(s_2)}-\frac{g(s_1)}{A'(s_1)} .
$$

The interval length is between 118000 and 128000, $b\ge6$ and the same radius bounds hold throughout. Thus $|\partial_k\Phi|>V=230000$. A second differentiation gives $|\partial_k^2\Phi|<K=400$. Indeed the integral term for $\Phi/2$ contributes at most $128000(0.287)^2(1.0001)/6^3$ plus $2/(0.9999\cdot0.026)$ from its moving limits. The last two terms contribute at most $2(6.1)(10^{-9}/0.9999+1.3\times10^{-6}/0.026)/0.026^2$.

Integration by parts once gives

$$
 |\langle C e^{-i\Phi}\rangle|
 \le\frac{C_0/h_0+C_1+C_0 K/V}{V}<2.553\times10^{-6}.
$$

Finally extend the piecewise bounds to every $k$ in the interval by enlarging the range of $b$ on each piece by $h_0$ at each end, over the longest intervening interval. Assume $\delta<4\times10^{-8}$ and $\int|\kappa-g|\,ds<0.00065$ as checked in the script. The second estimate uses $U=|u|+|z|$, $|r-n|\le U$, $|r'|\le2gU+|z'|$ and

$$
 |\kappa-g|\le\frac{gU^2}{2}
 +\frac{(\mu\alpha/w+U)(2gU+|z'|)}{3.9}
$$

where $r_z>0.95$. Restoring the phase correction costs at most $2C_0(0.00065)$, and restoring the omitted transitions costs $4R\delta+\delta^2$. Adding these terms and dividing by the lower bound on $\langle M\rangle$ gives the stated 3.5% result. It does not certify an average over all momenta, finite spatial patches or a coherent backreaction trajectory.

## Numerical replay

Run [recross.py](recross.py) with NumPy and SciPy beside the four trace arrays, two birth arrays, two zero-state files and [recross.json](recross.json).

    python -I -B recross.py

The direct windows use DOP853 tolerance $2\times10^{-12}$ relative and $4\times10^{-14}$ absolute. The propagator is reconstructed from one column using the traceless Hermitian generator, after checking its squared norm and normalizing. The bridge uses six-point Gauss integration on each spline piece and separate accurate sums for $g$ and $\kappa-g$. The largest pre-normalization squared-norm defect was below $9\times10^{-11}$ at the primary tolerance. Loosening the tolerances 100-fold and raising the quadrature order to ten changed $P$ by less than $8\times10^{-8}M$. Changing $B$ to 4 changed it by less than $1.9\times10^{-7}M$. A separate short reversal sampled $A=8-(s/155)^2$ and $\alpha=1+0.08\sin(0.003s)$ at 201 evenly spaced points from $-800$ to $800$. For $k=0,\ell=0.05,B=4$ the same method agreed with direct two-component evolution over the complete interval to within $5\times10^{-10}$ absolute probability in both blocks. None of these solver checks resolves the physical phase sensitivity to the input histories.
