# A cutoff limit for the coupled equations at contact

**The prepared contact accelerations converge as the canonical momentum radius increases.** This statement uses the logarithmic prescription with reference momentum one, the two-term graph of [the contact construction](contact.md), and the same fixed contact data. For every $K\ge R=10^6$ the algebraic contact equations have a unique solution in the trial box. These solutions differ from their infinite-radius limit by at most $3\times10^{-20}/K$ in Euclidean distance in the model units.

The limit here concerns the contact equations alone. For very large $K$ the coefficient $1-Z$ of the subsequent wave equation may vanish or change sign. We do not divide by this coefficient or assert continuation in that regime.

## Uniform estimates on the graph

Use trial variables $(d,h)=(y'(0),\dot H(0))$ with $|d|\le10^{-12}$ and $|h|\le1000$. At a site put $v=(0,m'_0)$, $w=v'_0=(P_{\rm wave}d,\mu(h+2H_0^2)/\lambda^2)$ and $\omega=\sqrt{r^2+\mu^2}$ for $r=|p|$. Use $.28<\mu<.287$ and
$$
 \kappa=\frac{q^2}{2\pi^2}<.005,\qquad j=7.5\times10^{-15},\qquad
 |v|<3\times10^{-14},\quad |w|+3|v|^2/.28<4\times10^{-12}.
$$
Write $P,N$ for the positive and negative projectors at contact. The graph slope
$$
 J=J_1+\mathbf{1}_{r\ge R}\frac{P\Gamma(w-3\mu m'_0 v/\omega^2)N}{8\omega^3},
 \qquad J_1=\frac{P\Gamma(v)N}{4i\omega^2}
$$
obeys $\|J\|\le b=j/\omega^2$ by [the contact estimates](contact.md), independently of $K$. Differences between trials satisfy $\|\delta J\|\le\mathbf{1}_{r\ge R}|\delta w|/(8\omega^3)$. Norms of matrices below are operator norms. The occupied projector has
$$
 C=N+J+J^\dagger+\mathcal R,\qquad
 \|\mathcal R\|\le3b^2,\qquad \|\delta\mathcal R\|\le8b\|\delta J\| .
$$
Indeed, with $Q=(I+J^\dagger J)^{-1}$ the remainder is
$JJ^\dagger+(N+J)(Q-I)(N+J)^\dagger$.
Use $\|Q-I\|\le b^2$, $\|\delta Q\|\le2b\|\delta J\|$ and $b<.01$.

## The four current components

Use the angular mean denoted by a bar. Define the local subtracted vector
$$
 I_K=\kappa\int_0^K r^2\,\overline{\operatorname{tr}\boldsymbol\Gamma(C-N)}\,dr
 -\frac\kappa2\,\mathsf B w\log K,\qquad
 \mathsf B=\operatorname{diag}(2/3,2/3,2/3,1).
$$
The spatial components projected onto the wave profiles give $\widetilde{\mathcal J}$ and the averaged fourth component times $\mu$ gives $\widetilde M$. In particular the subtraction already uses the **trial** accelerations.

The imaginary coefficient of $J_1$ makes its linear vector trace vanish. For $r\ge R$ the angular mean from the other linear term, including its adjoint and multiplied by $r^2$, is
$$
 \frac{r^2}{2\omega^3}\mathsf B_r(w-3\mu m'_0v/\omega^2),
 \quad
 \mathsf B_r=\operatorname{diag}
 (1-r^2/(3\omega^2),1-r^2/(3\omega^2),1-r^2/(3\omega^2),r^2/\omega^2).
$$
This follows from the Clifford trace in [the current calculation](current.md). Subtract $\mathsf B w/(2r)$ from the radial integrand before multiplying by $\kappa$. The remaining integrand $E_r$, including the projector remainder, satisfies
$$
 |E_r|\le\frac{4\times10^{-12}}{r^3}+\frac{12j^2}{r^2},
 \qquad
 |\delta E_r|\le\frac{|\delta w|}{r^3}.
$$
Indeed $\|\mathsf B_r-\mathsf B\|\le\mu^2/r^2$ and $1-r^3/\omega^3\le3\mu^2/(2r^2)$. Thus the coefficient error on $w$ is at most $5\mu^2/(4r^3)$ and the mass correction costs at most $3\mu|v|^2/(2r^3)$. Tracing the nonlinear remainder against any unit Clifford direction costs at most four times its norm, giving an additional difference bounded by $4j|\delta w|/r^3$.

Below $R$ the unsubtracted integral is trial independent and bounded by $12\kappa j^2\pi/(4\mu)$ using $\int_0^\infty r^2/\omega^4\,dr=\pi/(4\mu)$. The remaining subtraction from 1 to $R$ has coefficient $(\kappa/2)\log R<.035$. Integration gives
$$
 |I_K|<1.5\times10^{-13},\qquad |\delta I_K|\le.036|\delta w|,
$$
$$
 |I_\infty-I_K|\le\kappa\left(\frac{2\times10^{-12}}{K^2}+\frac{12j^2}{K}\right)
 <\frac{2\times10^{-20}}{K},\qquad
 |\delta(I_\infty-I_K)|\le\frac{\kappa|\delta w|}{2K^2}.
$$

## Contact energy

Let $\widetilde D_K=D_K-\kappa |v|^2\log K/4$, including spatial averaging. For $J_1$ alone both squared singular values equal $a=|v|^2 r^2/(16\omega^6)$, so the energy per momentum is $4\omega a/(1+a)$. Replacing it by $4\omega a$ costs at most $4j^4/\omega^7$. The resulting subtracted energy is
$$
 \frac{\kappa |v|^2}{4}\left[
 \operatorname{asinh}(K/\mu)-x-x^3/3-\log K\right],\qquad x=K/\sqrt{K^2+\mu^2}.
$$
The bracket has modulus below 4 and tail bounded by $5\mu^2/(4K^2)$ since its derivative is $(x^5-1)/K$.

For two slopes bounded by $b$, their energy difference per momentum is at most $8\omega b\|\delta J\|$ from the exact energy $2\omega\operatorname{tr}(I-Q)$. Thus adding the second graph term costs at most $\kappa j(4\times10^{-12})/R$ after integration. Writing $s$ for Euclidean distance between trial pairs, the RMS of $|\delta w|$ is at most $s$ by profile orthonormality. It follows that
$$
 |\widetilde D_K|<10^{-29},\qquad
 |\delta\widetilde D_K|\le\kappa j s/R,\qquad
 |\delta(\widetilde D_\infty-\widetilde D_K)|\le\kappa j s/K .
$$
Here one may bound $\int_0^\infty r^2/\omega^7\,dr$ by $\pi/(4\mu^4)$. In particular
$$
 |\widetilde D_\infty-\widetilde D_K|
 \le\kappa\left[\frac{5\mu^2 |v|^2}{16K^2}
      +\frac{j^4}{K^4}+\frac{4\times10^{-12}j}{K}\right]
 <\frac{2\times10^{-28}}{K}.
$$

The sign is also fixed for this preparation and reference scale. Since $|m'_0|>.28611(.000045)/452540942>2.8\times10^{-14}$ at contact and $\kappa>.004$, the leading subtracted term exceeds $3.92\times10^{-31}$. Indeed the bracket decreases to $\log(2/\mu)-4/3>1/2$ using $e^{11/6}<2/.287$. The nonlinear error and second graph correction together are smaller than $2\times10^{-34}$. Thus the combined density at contact exceeds $7\times10^{-56}$ in shell units, including the nonnegative magnetic seed. The instantaneous vacuum has negative initial density with the same subtraction on the finite range in [the shell proof](logshell.md). The sign depends on the subtraction convention and preparation.

## A common contraction at every radius

At contact the incident and reflected fluxes, scalar energy and electric wave coefficients all vanish. Set
$$
 E=\epsilon(|x_0|^2/2+\widetilde D_K),\qquad
 \mathcal T=\epsilon\widetilde M,\qquad
 \Delta=H_0^2+a_0^{-2}-E(2+E)-m_g/a_0^4 .
$$
Use the archived mass or take $\Delta=0$ throughout. In the [subtracted equations](logshell.md), evaluate the subtractions directly on the trial pair. The fixed point map is
$$
 d_{\rm out}=-\operatorname{diag}(c_n)x_0-\widetilde{\mathcal J},\qquad
 h_{\rm out}=-a_0^{-2}-2H_0^2-2E^2+2\Delta+(1+E)\mathcal T .
$$
The second formula uses $2E(2+E)-4E(1+E)=-2E^2$. At a fixed point this gives precisely the contact equations used in the finite model. There is no division by a cutoff-dependent kinetic coefficient.

Volume projection has norm one, and $\mu<1$. Therefore $|d_{\rm out}|<2\times10^{-13}$ and $|\delta d_{\rm out}|\le.036s$. With $\epsilon<2.001\times10^{-25}$ the bounds above give $|E|<10^{-53}$, $|\mathcal T|<10^{-37}$, $|\Delta|<10^{-17}$ and $|h_{\rm out}|<1$. In differences one has $|\delta\Delta|\le3|\delta E|$ and
$$
 |\delta h_{\rm out}|\le7|\delta E|+2|\delta\mathcal T|<10^{-24}s
 \qquad (s>0).
$$
These estimates also hold at infinite radius. The maps are contractions on the same closed box with constant $.037$. For a common trial input the output at $K$ differs from the limiting output by at most $2.1\times10^{-20}/K$ by the tail bounds above. Dividing by $1-.037$ proves the stated fixed point estimate.

The limit depends on the chosen preparation, reference scale and gap prescription. It concerns the initial accelerations and subtracted contact observables. It supplies no positive-time limit for the coupled fields.
