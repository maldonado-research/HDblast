# Does the prescribed pulse fit below a candidate bulk scale?

Reducing the bulk length increases the estimated primordial scalar amplitude. It also increases the physical frequency of every feature of the incident pulse. Test how much of the same archived drive survives a reference frequency cut.

## Assumptions

Use natural units and define the reduced bulk scale by $M_5^3=1/\kappa_5^2$. The junction normalization $\sigma=6M_5^3/L$ and low-density matching $\sigma=6\bar M_4^2/L^2$ give

$$
 \ell=\bar M_4 L,\qquad M_5 L=\ell^{2/3}.
$$

Use a trial cutoff $\Lambda=\beta M_5$ in angular frequency in the rest frame of the shell. A mode of dimensionless angular frequency $\omega$ has physical energy $\omega/L$. Its cutoff in model units is $W=\beta\ell^{2/3}$. Taking $\beta=1$ is a sensitivity check. Quantum gravity does not supply us with an exact hard cutoff on this classical boundary source.

## Analytic bound and numerical test

Extend the interpolated pulse $j(t)$ by zero before contact and beyond the archived endpoint, as in the dynamics. Set $J(\omega)=\int j(t)e^{-i\omega t}dt$. The squared norm $E=\int j^2dt$ is also the time integral of the incident power term. The fraction kept by ideal low-pass projection is

$$
 f(W)=\frac{1}{\pi E}\int_0^W|J(\omega)|^2d\omega
 \le \frac{W}{\pi E}\left(\int|j|dt\right)^2
 \le C W .
$$

This follows from Parseval's identity for real $j$ and the triangle inequality. On a segment of duration $h$, write $j=c+ds$ with $-1/2\le s\le1/2$, where $c$ is the endpoint average and $d$ the endpoint difference. Then $E=\sum h(c^2+d^2/12)$ and $C=[\sum h(|c|+|d|/4)]^2/(\pi E)$. This bounds the low-frequency content without differentiating the jump at the cutoff. The result also bounds approximation by any band-limited drive. The minimum squared error on the entire real line divided by $E$ is $1-f(W)$, attained by the ideal projection. Such a projection generally starts before contact and is not an admissible causal replacement.

The exact segment transform is

$$
 h e^{-i\omega t_{\rm mid}}\left[c\,\mathrm{sinc}(x)+
 \frac{id}{2}\mathrm{sinc}'(x)\right],\qquad
 x=\omega h/2,\qquad \mathrm{sinc}(x)=\sin(x)/x .
$$

The numerical test evaluates the summed transform and integrates over frequency by Gauss-Legendre quadrature, checking 64 against 128 nodes. For the two fine inputs the constants $C$ are approximately 0.00048955 and 0.00053382. The following frequencies are numerical estimates in model units. The last two columns take $\beta=1$.

| Input | Norm fraction | Required $W$ | Minimum $L$ in metres | Conditional $r$ ceiling |
|---|---:|---:|---:|---:|
| 0 | 0.50 | 1318.86 | $3.88\times10^{-30}$ | 0.00115 |
| 1 | 0.50 | 1220.15 | $3.45\times10^{-30}$ | 0.00145 |
| 0 | 0.90 | 3774.84 | $1.88\times10^{-29}$ | 0.0000488 |
| 1 | 0.90 | 3537.57 | $1.71\times10^{-29}$ | 0.0000593 |

## Connection with an assumed tensor spectrum

At the reference scalar amplitude $A_s=2.1\times10^{-9}$, the leading four-dimensional vacuum tensor estimate gives

$$
 r=\frac{2H_*^2}{\pi^2 A_s\ell^2}
 =\frac{2\beta^3 H_*^2}{\pi^2 A_s W^3}.
$$

For any chosen retained fraction $f_0$, let $W_0$ be its required frequency. Then $L\ge(W_0/\beta)^{3/2}/\bar M_4$, and $r$ can be no larger than the right side evaluated at $W_0$ at the same $H_*$. The table uses $H_*\le.165$ in model units as a conditional benchmark. These limits scale with $H_*^2$ and $\beta^3$ and assume the specified vacuum tensor law. They do not apply to arbitrary sourced tensors or to a bulk theory that changes that law.

The calculation diagnoses the bandwidth of this prescribed input. It measures neither the number of gravitons nor any physical energy loss. A different ultraviolet completion, different trial scale or temporally broader pulse could change the conclusion. A modified source would require recomputing the barrier crossing, expansion and perturbations before claiming the same result.
