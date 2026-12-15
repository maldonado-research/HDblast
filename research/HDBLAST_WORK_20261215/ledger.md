# Resolving a small energy excess in two larger work terms

[Study guide](README.md) · [Derivation](work.md) · [Code](ledger.py) · [Sharp cutoffs](ledger.csv) · [Smooth tapers](moving.csv)

**The sign changes as the cutoff is raised.** For one parent and the pulse below, the apparent deficit at $X=8\pi$ becomes an excess by $16\pi$. An independent calculation to infinite frequency gives an excess of about 4.49 parts per million of the corresponding free parent energy, weighted by the same transition count. This is a property of the prescribed pulse. Other profiles at this horizon can give a deficit, as in the [trial profiles](../HDBLAST_SOFT_20261215/cost.md).

## 1. Setup and normalization

Use the longest [observation horizon](../HDBLAST_SOFT_20261215/moments.md), $T=0.31486$ in $\ln a$, for a parent born at $\ln a=0$. Take $q(v)=q_i e^{-3v/2}$ with $v=\ln a$, $q_i=20$, $g=5.1\times10^{-7}$ and $\mu=0.01$. Set

$$
 P=\sqrt{1-4\mu^2}/2,\quad A=e^{T/2}-1,\quad L=\frac{2A}{g q_i}\simeq33431.14,\quad
 r=t/L,\quad a=(1+Ar)^2,\quad \Omega=\sqrt{P^2+\mu^2a^2},\quad d=\Omega-P .
$$

Here $L$ is dimensionless conformal age. Comoving energies use the field mass as unit. All primes below denote derivatives with respect to **$r$** unless marked otherwise. Use the [cubic ramp](ramps.md) $R(z)=3z^2-2z^3$ on $[0,1]$, zero below and one above. For this birth choose $h(r)=R(5r)R(5-5r)$. Each ramp lasts $L/5$.

Use the [pair spectrum](../HDBLAST_SOFT_20261215/window.md) and [work identity](work.md) with **all counts, energies and work divided by $\eta$**. For $x=L\sigma$, $X=L\Lambda$, $u_+=0$, $u_-=2PL$ define

$$
 f_j(r)=h(r)\sqrt{1\pm P/\Omega(r)}e^{i\phi(r)},\quad \phi'=Ld,\quad
 \mathcal F_j(r,x)=\int_0^r f_j(s)e^{-ixs}ds,\qquad
 \frac{dN}{dx}=\sum_j\frac{x+u_j}{4\pi}|\mathcal F_j|^2 .
$$

The sign matches $j$. Integrate the density to $X$ for the partial count $N_X(r)$. The drift is $B_X=\int_0^1\Omega' N_X(r)dr$. The endpoint excess $\Delta_X$ is the final count density integrated with weight $x/L-d(1)$. The explicit work $W_X$ comes from differentiating the real vertex in [work.md](work.md). We evaluate all three separately.

## 2. A time-domain finite part

Fix the subtraction scale $\lambda=1/L$ for this birth, so $B_X=C\log X+B_*+o(1)$. For an ensemble with one common frequency scale, account for each age's change of scale before adding finite parts. For $f,g$ restricted to $[0,r]$ write the real positive-frequency inner product as

$$
 \mathcal J_r(f,g)=\operatorname{Re}\int_0^\infty
 \overline{\widehat f(x)}\widehat g(x)\frac{dx}{2\pi}
 =\frac12\operatorname{Re}\int_0^r\overline f g\,dt
 -\frac1{2\pi}\int_{0<s<t<r}
 \frac{\operatorname{Im}[\overline{f(t)}g(s)-\overline{f(s)}g(t)]}{t-s}\,ds\,dt .
$$

This follows from the [half-line Fourier projection](../HDBLAST_SOFT_20261215/moments.md). Set $v_j=-if_j'$ on the interval. For either channel $x\mathcal F=i f(r)e^{-ixr}+\widehat v$. The endpoint term in the real first moment contains $(1-e^{-iX(r-s)})/(r-s)$ multiplied by $f(r)\overline{f(s)}$. Split off $f(s)=f(r)$ in that factor. The real integral for the constant is $\log(Xr)+\gamma_{\rm E}-\mathrm{Ci}(Xr)$. The remaining oscillatory term vanishes by the Riemann–Lebesgue lemma. After subtraction of $|f(r)|^2\log X/(2\pi)$ from $\int_0^X x|\mathcal F|^2 dx/(2\pi)$ the limit is

$$
 K_r(f)=\mathcal J_r(f,-if')+\frac1{2\pi}\left[
 |f(r)|^2(\log r+\gamma_{\rm E})+
 \int_0^r\frac{\operatorname{Re}\left[f(r)\overline{(f(s)-f(r))}\right]}{r-s}ds\right].
$$

The uniform estimate in [work.md](work.md) permits integration against $\Omega'$. Thus

$$
 C=\int_0^1\Omega'\frac{h^2}{2\pi}dr,\qquad
 B_*=\frac12\sum_j\int_0^1\Omega'(r)
 [K_r(f_j)+u_j\mathcal J_r(f_j,f_j)]dr .
$$

Exchanging the time integrals gives the weight $\Omega(1)-\Omega(t)$ on the triangle $s<t$ and on the diagonal for the $\mathcal J$ terms. The endpoint correction keeps its factor $\Omega'(r)$. At the final time $f_j(1)=0$, so

$$
 N_\infty=\frac12\sum_j[\mathcal J_1(f_j,v_j)+u_j\mathcal J_1(f_j,f_j)],\qquad
 \Delta_\infty=\frac1{2L}\sum_j[\mathcal J_1(v_j,v_j)+u_j\mathcal J_1(f_j,v_j)]-d(1)N_\infty .
$$

## 3. Two corrections at large sharp cutoff

For this piecewise smooth $C^1$ ramp, $f(0)=f'(0)=0$. Successive integrations by parts give the upper-end contribution to $\mathcal F$ as $e^{-ixr}(if/x+f'/x^2-if''/x^3)$. At the same order $x^{-3}$ there are terms proportional to $e^{-ixs}$ from the initial second derivative and the jumps in $f''$ at joins $s<r$. The remainder is uniformly $O(x^{-4})$ on the pieces. In the derivative of $B_X$ with respect to $X$, each cross term between a join and the leading upper endpoint acquires an extra inverse power from integrating $e^{ix(r-s)}$ against its piecewise smooth weight in $r$. Squaring and integrating the nonoscillatory terms gives

$$
 B_X=C\log X+B_*-\frac{D}{X}-\frac{E}{2X^2}+O(X^{-3}),\quad
 D=\int_0^1 D_r\,dr,\qquad D_r=\frac{\Omega'h^2 Ld(2+P/\Omega)}{2\pi},
$$

$$
 E=\int_0^1\frac{\Omega'}{4\pi}\sum_j
 \left[|f_j'|^2-2\operatorname{Re}(\overline{f_j}f_j'')+
 2u_j\operatorname{Im}(\overline{f_j}f_j')\right]dr .
$$

Here $E$ labels a correction coefficient. The code evaluates the summed bracket as
$2(h')^2-4hh''+3h^2P^2(\Omega')^2/[2\Omega^2(\Omega^2-P^2)]+(6+4P/\Omega)h^2(Ld)^2$.

| Time projection | Value |
|---|---:|
| $N_\infty$ | 6.973065631 |
| $\Delta_\infty$ | 0.00001564976031 |
| $B_*$ | 0.0002800039158 |
| $C$ | 0.00001042148606 |
| $D$ | 0.0001480746744 |
| $E$ | 0.001694213355 |

At $X=1024\pi$ direct frequency integration gives $W_X=0.0003797735842$, $B_X=0.0003641238282$ and $\Delta_X=0.00001564975602$. With $R_X=B_X-C\log X-B_*$, the ratios $-XR_X/D$ and $-2X^2(R_X+D/X)/E$ are 1.00178 and 1.00254. The residual after both corrections is $-1.69\times10^{-12}$ at $512\pi$ and $-2.08\times10^{-13}$ at $1024\pi$.

## 4. A moving taper in the interaction

Multiply the vertex by $S(x/(X\rho))$. Use $\rho=1$ or $\rho=a$, testing fixed comoving and fixed physical thresholds on the pair offset. Set $S=1$ below 1, $S=0$ above 2 and $dS/dy=-630[(2-y)(y-1)]^4$ for $1<y<2$. Both tests agree with the sharp calculation below $X$. We integrate the additional modes only. The two density terms in [work.md](work.md) give

$$
 \delta B_X=\delta B_\infty+\frac1X\int_0^1D_r\left[1+\frac{J-1}{\rho}\right]dr+O(X^{-2}),
 \qquad J=\int_1^2 S(y)^2\,dy/y^2 .
$$

Indeed integration of $x^{-2}$ from $X$ to $X\rho$ gives $(1-1/\rho)/X$, and the taper contributes $J/(X\rho)$. The limiting shift uses the $x^{-1}$ term. In order $\rho=1,a$, at $512\pi$ the drift shifts are 1.00745 and 1.00698 times their limits. After subtracting those limits the ratios to the predicted $1/X$ terms are 1.00608 and 1.00574.

For $\rho=a$ at $512\pi$ the explicit taper derivative contributes $-0.0030101201$, while the total work shift is $+0.00000537458$. Subtracting the predicted linear term from the derivative contribution gives $1.00240$ times the predicted constant $-C$. The endpoint excess changes by just $2.63\times10^{-11}$. This cancellation tests the work identity with a time-dependent regulator. It does not fix a unique physical split of the separate finite parts.

## 5. Replay and numerical checks

Run in this directory with Python, NumPy and SciPy. The reference run used versions 3.12.14, 2.3.5 and 1.17.0 respectively.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B ledger.py
~~~

Add **--write** to regenerate the tables. The default command checks all 18 rows, allowing relative differences up to $10^{-7}$ except for the absolute balance norms, which must be below $10^{-10}$ in both the saved and recomputed data.

* Direct quadrature uses frequency panels of width at most $2\pi$ and $5\lceil b/40\rceil$ equal time panels for each frequency band with upper endpoint $b$. Integrated Legendre interpolants give partial amplitudes inside a time panel, with complete panels accumulated separately. The phase uses 12-point Gauss quadrature. Refining time and frequency nodes per panel from $(14,7)$ to $(18,10)$ changed the sharp results by at most $2.8\times10^{-9}$ relatively. For the smooth additions, $(16,6)$ to $(20,9)$ gave at most $2.1\times10^{-7}$.
* The time projection uses a separate phase primitive from eight terms in the binomial series for $d$ in $(\mu a/P)^2<0.001$. Split the interval at both ramp joins. Divide adjacent rectangles into two triangles at the common corner to absorb the small denominator with the Jacobian. Changing from 24 to 48 nodes per coordinate changed the six projected values by less than $3\times10^{-14}$ relatively.
* In [ledger.csv](ledger.csv), **LambdaL_pi** is $X/\pi$, **WminusB** is the independently integrated $\Delta_X$, **count** is $N_X(1)$, **log_coeff** is $C$ and **B_doubling_ratio** is $(B_X-B_{X/2})/(C\log 2)$ with zero for the first row. In [moving.csv](moving.csv), **moving** is 0 for $\rho=1$ and 1 for $\rho=a$. The **extra** columns give changes from the fixed sharp cutoff. **work_motion** is the taper derivative contribution, **shift_limit** the predicted drift shift at infinity and **motion_linear** the linear term in that work component.
* In both tables **balance_abs** integrates the absolute residual per frequency and channel before cancellation between modes. It stays below $8\times10^{-18}$ on the fine grids. The three integrals share amplitudes. The refinements and time projection check numerical consistency without supplying rigorous error bars or observational evidence.
