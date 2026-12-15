# Can both visible compartments be thermal?

**The prescribed routing fails a two-state entropy test.** If every
coupled heavy energy satisfies $h_i/T_B\ge20$, at least one of two
explicit initial states has negative total entropy production under
the extra thermal assumptions below. This includes the prescription
that routes only net power. The [delay model][delay] leaves the waiting
component nonthermal. Its energy bounds do not require those assumptions.

## Local test

Freeze expansion parameters $a,q$ and switch off production. Use collision
derivatives per unit $\log a$ and comoving energies $e_i=a h_i$.
Keep the [heavy generator][first] at the temperature of the active
reservoir $B$. Write $\beta_B=1/(aT_B)$ and
$f(x)=1/(1+\exp x)$. For diagonal occupations $p_i$ at the test instant,

$$
 J_+=\int\sum_i\frac{e_i\gamma_i}{gq}p_i\,dC,\qquad
 J_-=J_0=\int\sum_i\frac{e_i\gamma_i}{gq} f(\beta_B e_i)\,dC .
$$

Here $\gamma_i$ are the diagonal rates, $dC$ is the heavy mode measure
and $0<J_0<\infty$. Off-diagonal terms drop out of the instantaneous
power for these states. Both finite sums and the momentum integral work.
Set $P=J_+-J_0$ and use the energy assignment

$$
 U'=\max(P,0)+r\min(J_+,J_0)-\lambda U,\qquad B'=P-U'.
$$

The coefficients $0\le r\le1$ and $\lambda\ge0$ may depend on the frozen
background and on $B$. They must take the same values in the two tests,
independent of $U$ and the heavy state.

Suppose both components are equilibrium radiation with fixed positive
capacities, zero chemical potentials and additive entropy. For inverse
comoving temperatures $\beta_U,\beta_B$ this means

$$
 B=b\beta_B^{-4},\qquad U=s b\beta_U^{-4},\qquad
 S'_{\rm rad}=\beta_B B'+\beta_U U',\qquad b,s>0 .
$$

Assume no additional work, correlation or entropy reservoir. Prepare
the heavy modes in independent thermal states $p_i=f(\beta_H e_i)$.
Their fermionic entropy derivative is
$S'_H=\int\sum_i\log[(1-p_i)/p_i]\,p_i' dC=-\beta_H P$.
This also follows from differentiating the Gibbs entropy at the initial
state. No later diagonality assumption enters. Thus the test is

$$
 \Sigma=S'_H+S'_{\rm rad}
 =(\beta_B-\beta_H)P+(\beta_U-\beta_B)U'\ \ge0 .
$$

## The obstruction survives tuning

At $\beta_H=\beta_B$, $P=0$ and $U'=rJ_0-\lambda U$.
As $U$ passes through $sB$, the factor $\beta_U-\beta_B$ changes sign.
Nonnegative entropy production on both sides therefore requires
$\lambda sB=rJ_0$. Even allowing this tuning at every $B$ fails.

Fix $B>0$, write $\ell=\lambda sB/J_0$, $d=0.001$, $z=0.01$,
$u=(1+d)^4$ and $v=(1-2z)^4$. Direct substitution gives

| State | $\beta_H/\beta_B$ | $\beta_U/\beta_B$ | $\Sigma/(\beta_B J_0)$ |
|---|---:|---:|---:|
| 1 | $1$ | $1+d$ | $d(r-\ell/u)$ |
| 2 | $1-z$ | $1-2z$ | $z(-P/J_0-2r+2\ell/v)$ |

In state 2 the heavy gas supplies positive net power. For
$x=\beta_B e_i\ge20$, applying $\exp y\ge1+y$ twice gives

$$
 \frac{f((1-z)x)}{f(x)}-1
 =\frac{\exp(zx)-1}{1+\exp(-(1-z)x)}
 \ge \frac{zx}{1+1/(1+(1-z)x)}\ge\frac{104}{545}.
$$

The same bound holds for $P/J_0$ by positive weighting.
Give state 2 weight $w=dv/(2zu+dv)$ and state 1 weight $1-w$.
This cancels $\ell$ exactly. The smaller entropy rate obeys

$$
 \frac{\min(\Sigma_1,\Sigma_2)}{\beta_B J_0}
 \le wz\left[2r(u/v-1)-104/545\right]
 < -6\times10^{-6}.
$$

Run **python3 -I -B entropy.py**. The [check](entropy.py) uses exact
fractions for the cancellation and uniform margin, then evaluates
108 pairs of one-mode examples from the individual entropy derivatives.
For $x=20$ and $r=\ell=s=1$ the normalized rates are about
$+3.99\times10^{-6}$ and $-5.31\times10^{-4}$. The normalization matters.
The absolute power $J_0$ can be exponentially small.

The result rules out a closed, entropy-producing two-thermal-reservoir
interpretation valid for all preparations under these assumptions.
It makes no claim about which instantaneous states the expanding
empty-start solution reaches, or about a genuinely nonthermal waiting
population with its own kinetics.

## A different model with reciprocal exchange

For comparison, let the heavy gas interact with $U$ at $T_U$ in both
directions and transfer $Q=k(U-sB)$ to $B$ with $k\ge0$. Then
$U'=P(T_U)-Q$ and $B'=Q$. The [thermal free-energy inequality][warm]
gives $S'_H+\beta_U P(T_U)\ge0$ for the covariance entropy. Exchange adds
$(\beta_B-\beta_U)Q\ge0$. This changes the inverse rates and assumes
internal equilibration of $U$. It supplies neither a scattering rate nor
an expansion bound for this alternative.

[delay]: https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/delay.md
[first]: https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/first.md
[warm]: https://github.com/maldonado-research/HDblast/blob/967af76c8cead537bdeb6c9f7b4278a7bf53b623/research/HDBLAST_OVERLAP_20261215/warm.md
