# How much can the nonlinear trajectories differ?

**Over the entire early interval the electric coefficient vectors in any two allowed runs stay within $6.7\times10^{-21}$ of each other.** This is less than **0.00056% of either terminal field norm**. The denominator is the terminal norm even for earlier times, when a field may vanish. The estimate allows a change of cutoff, spatial placement, initial graph and contact gap convention at once. It compares each wave's coefficient. Local fields at a given position need not agree if their spatial profiles differ.

Use [the coupled interval estimate](history.md) with the same incident signal at the same resolution, the same contact geometry, parameters and initial magnetic vector in both runs. Keep the stated subtraction, including its reference momentum. The times compared are common conformal times $\eta\in[0,T]$, $T=20000$. Quantities with a difference symbol refer to these two runs unless indicated. The [checker](compare.py) verifies the arithmetic margins.

## 1. Gravity and the scalar

We first compare at common **proper time** until the earlier endpoint. By the spinor bounds in [history.md](history.md), with $w=\sqrt{|p|^2+\mu^2}$, $l=4\times10^{-13}$, the diagonal deviation of the occupied projector from the negative levels has norm at most $2l^2/w^4$. Its trace against the positive projector therefore costs at most $4l^2/w^4$. Since $\omega<1.001 w$,
$$
 D\le 8.01\,l^2(26\kappa)<2\times10^{-25}.
$$
Here $D$ means instantaneous excitation energy. Combining the [finite shell relations](../HDBLAST_INITIAL_STATE_20261213/logshell.md) with the mass bound $|M|\le .028K\sqrt D$, $|y|<4.5\times10^{-15}$ and $|x|\le X=3.85\times10^{-18}$ gives
$$
 |\widetilde r|<3\times10^{-48},\qquad
 |\widetilde{\mathcal T}|<10^{-27},\qquad
 |G_{\rm sc}|=\epsilon B|x\cdot y|/\alpha^4<10^{-46}.
$$
For the density this includes the shift $-\xi H^2$. For the trace it includes $-2\xi(\dot H+2H^2)$. These are absolute errors small enough that we can compare to a common scalar and gravity equation without any ultraviolet derivative estimates.

For clarity, write $j=j_{\rm in}$, $b=b_s(\phi)$, $P_r=(j-bu)^2$ and $E=V(\phi)+u^2/2+\widetilde r$. Use the [shell functions](https://github.com/maldonado-research/HDblast/blob/13b8ab61d6a724b83ce55469f7a7e40894b6e646/research/HDBLAST_SPHERICAL_CURRENTS_20261213/model.md) and the constant gap residual $\Delta$ from the finite shell proof. At common proper time the incident amplitude is identical. The equations used for comparison are
$$
\begin{aligned}
 \dot\phi&=u,\qquad\dot\alpha=H\alpha,\\
 \dot u&=2bj-(b^2+3H)u-V_\phi-G_{\rm sc},\\
 \dot H&=-(a_0\alpha)^{-2}-2H^2+2E(2+E)+2\Delta\\
 &\hspace{10mm}-(1+E)(3u^2+4\widetilde r-\widetilde{\mathcal T})-j^2-P_r .
\end{aligned}
$$
Use $\alpha>.9999$, $|H|<.00067$, $|u|<.0095$, $|j|<1.72$, $b<151$, $|\phi|<.0004$. Differentiating the rational factors in $b$ gives $|b'(\phi)|\le151\cdot10^6(1+1/69)<154\times10^6$. On this box $|V_\phi|<30$, $|V_{\phi\phi}|<90000$.

Measure differences by $N=\max(40000|\delta\phi|,|\delta u|,|\delta H|,|\delta\alpha|)$. Holding $\widetilde r,\widetilde{\mathcal T},G_{\rm sc},\Delta$ fixed, the Lipschitz constant of the displayed system in that norm is below 50000. For the scalar row use
$$
 [2(1.72+151\cdot.0095)154\cdot10^6+90000]/40000
 +151^2+3(.00067)+3(.0095).
$$
For the gravity row the variation of $E$ costs at most $(30/40000+.0095)N$ and that of $P_r$ at most $2(1.72+151\cdot.0095)(151+.0095\cdot154\cdot10^6/40000)N$. The remaining coefficient bounds are in the checker. Changing the held variables costs less than $5\times10^{-17}$ in the derivative norm, using $|\Delta|<10^{-17}$ in each run. The initial norm is zero. Since $t\le T/\lambda<.0000443$, Gronwall's inequality yields $N<10^{-20}$.

Returning to common conformal time, the two proper times differ by at most
$$
 .0000443\cdot 10^{-20}/.9999^2<5\times10^{-25}.
$$
Indeed at the smaller proper time integrate the difference in $1/\alpha$, then use $dt/d\eta\le1/\lambda$ for the other path. With $|\dot u|<800$ this gives
$$
 \sup|\delta g|=(B/\lambda)\sup|\delta(\alpha u)|<2\times10^{-19}.
$$

## 2. Comparing the wave coefficients

Let $Y=\sup|\delta y|$, $c_*=5.65\times10^{-9}$ and $e$ be the work-primitive remainder in [history.md](history.md), using the [sharper bound](refine.md) $|e|<3\times10^{-21}$. Integration of $x'=cy$ gives $\sup|\delta x|\le c_*TY$. At every time each run obeys
$$
 (1+\chi_K)y(\eta)=\int_0^\eta (g-c)x\,ds-e(\eta).
$$
Here $\chi_K=P_K(0)-1$ in the [dispersion calculation](modes.md). In particular $|\delta\chi_K|<.001/(4\times10^6)^2$. The bound $\int_0^T(|g|+c_*)\,ds<851$ now gives
$$
 Y\le851 c_*T Y
 +TX(2\times10^{-19})+6\times10^{-21}
 +\frac{.001}{(4\times10^6)^2}\,4.5\times10^{-15}.
$$
Since $851 c_*T<.097$, this proves the result and $\sup|\delta x|<7.6\times10^{-25}$. No closeness of the two quantum states in different momentum spaces is needed. The estimate bounds the spread over a specified finite band. It does not prove convergence as the cutoff goes to infinity.

## 3. Before calibration, changing the reference has a larger effect

Now take the **same cutoff and original initial graph rule** in the [two dynamical tests](sensitivity.md) with reference momenta one and $\mu$, keeping the trial charge fixed. Use the same incident signal, seed, profiles and gap convention, recomputing the initial accelerations in each case. Label the solutions 1 and 2. The gravity and scalar estimates in Section 1 still hold because both local coefficients lie between .023 and .04. In the integrated wave equation put $b_1=1+\chi_K$ and $b_2=b_1-\delta$ where $.001939<\delta<.001942$, so $.9997<b_2<1$.

At each time let $P$ be the diagonal positive part of $g_1-c$. Define
$$
 A(\eta)=\int_0^\eta P(s)x_0\,ds,\qquad
 (V y)(\eta)=\int_0^\eta P(s)c\int_0^s y(v)\,dv\,ds .
$$
In the supremum norm $\|V\|\le851 c_*T<.097$. The replacement of $g_i-c$ by $P$ in either integrated equation has error at most $TX(3\times10^{-8}+c_*+2\times10^{-19})$. This includes the change of the scalar trajectory. For the two comparison paths $p_i=(b_i I-V)^{-1}A$ the convergent geometric series therefore gives
$$
 \|y_i-p_i\|_\infty
 <\frac{3\times10^{-21}+TX(3\times10^{-8}+c_*+2\times10^{-19})}{.9997-.097}
 <6.4\times10^{-21}.
$$
Each term in the series for each component has the sign of the corresponding seed component or is zero. Each absolute component is nondecreasing in time. Thus $\|p_i\|_\infty=|p_i(T)|$. Because $p_2-p_1=\delta(b_2 I-V)^{-1}p_1$, keeping the first term for a lower bound and summing the norm estimates for an upper bound gives
$$
 \delta/b_2
 \le |p_2(T)|/|p_1(T)|-1
 \le\delta/(b_2-.097).
$$
Using $|y_1(T)|>1.2\times10^{-15}$, we conclude
$$
 \boxed{.00192< |y_2(T)|/|y_1(T)|-1 <.00217 .}
$$
The terminal field norm rises by **0.192% to 0.217%**. The lower bound exceeds 340 times the upper relative spread of Section 2. The two tests change different inputs. This compares a choice of *unmatched finite coefficients* to the cutoff sensitivity in a fixed prescription. [Matching the static response](calibration.md) removes that arbitrary dependence on the reference.

## 4. What the signed work can tell us

For any original run define $E_{\rm el}=|y(T)|^2/2$ and $\mathscr W=\int_0^T y\cdot\widetilde{\mathcal J}\,d\eta$. The static linear coefficient satisfies $.001722<\chi_K<.001724$. The locally reversible current $\chi_K y'$ contributes exactly $\chi_K E_{\rm el}$ because $y(0)=0$. By [the refined estimate](refine.md),
$$
 |\mathscr W/E_{\rm el}-\chi_K|<.000024 .
$$
The residual magnitude is below 1.5% of the positive signed work. Its sign is unresolved. One can move this static contribution to the wave side by using $(1+\chi_K)y'$ there and retaining the residual current on the right. That reassignment leaves the trajectory unchanged. It gives no lower bound on irreversible heating or late particle yield.
