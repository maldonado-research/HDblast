# Could the shell grow to today's curvature radius?

This conditional test asks how large a closed universe would be **today** if a specified amount of radiation at one point during expansion became an equilibrium bath and its comoving entropy then stayed constant. A turn into expansion alone does not settle this question.

## Normalization

Set $c=\hbar=k_B=1$ and write $L$ for the physical length corresponding to one simulation unit. It denotes a length here, distinct from power lost to the bulk. Assume the unit three-sphere metric and physical curvature radius $R=La$. To convert retained radiation $r$ to physical density $\rho_r=\sigma r$, match the coefficient of the linear matter term in the junction equation to low-density Einstein gravity with reduced Planck mass $M_4$.

$$
\frac{2r}{L^2}=\frac{\sigma r}{3M_4^2},\qquad
\sigma=\frac{6M_4^2}{L^2},\qquad
LT=\left(\frac{180r}{\pi^2 g_\rho}\right)^{1/4}\sqrt{M_4L}.
$$

The last step assumes $\rho_r=\pi^2g_\rho T^4/30$. A radiation pressure law does not imply thermal equilibrium. The primary calculation uses only $r$. The stored energy $x^2/2$ contributes pressure $x^2/6$ but carries no assigned bath entropy. Substituting $r+x^2/2$ tests instantaneous conversion of that entire store at the same radius. Using all material energy would additionally convert the scalar. Neither substitution bounds what later production during expansion could do. Bulk mass and wall tension are excluded.

## From entropy to curvature

With entropy density $s=2\pi^2g_s T^3/45$, let $\Delta$ be today's comoving bath entropy divided by its value at the chosen time. Then $R_0=La\,(T/T_0)(g_s\Delta/g_{s0})^{1/3}$. Closed geometry gives $\Omega_{K,0}=-1/(H_0R_0)^2$. Thus

$$
|\Omega_{K,0}|^{-1/2}=C Q\sqrt{M_4 L}\,\Delta^{1/3},\qquad
Q=a r^{1/4},\qquad
C=\frac{H_0}{T_0}\left(\frac{180}{\pi^2g_\rho}\right)^{1/4}
\left(\frac{g_s}{g_{s0}}\right)^{1/3}.
$$

The simulation itself supplies a monotonicity check. Under the delayed heating law, $d(Q^4)/d\tau=a^4\lambda x^2\ge0$. The instantaneous law instead gives $a^4u^2$. These relations hold for the specified fluid before the thermal interpretation. They explain why falling radiation density can coexist with an increasing $Q$. A shortfall at a finite time can still be repaired by later heating.

For the illustrative choices $L_b=50\,\mu\mathrm{m}$ and $|\Omega_{K,0}|\le K_b=0.005$, entropy conservation ($\Delta=1$) requires

$$
Q\ge Q_{\min}=\frac{1}{C\sqrt{K_b M_4 L_b}}
\simeq 1.51927\times10^{15}.
$$

The same threshold is necessary for every smaller $L$, with the degree counts fixed. For a given $Q>0$, entropy conservation requires $L\ge L_b(Q_{\min}/Q)^2$. At $L_b$, allowing later entropy production requires a multiplier of at least $\max[1,(Q_{\min}/Q)^3]$. This is a required increase if the budget falls short. No entropy source is supplied by the conversion formula.

## Inputs and limits

[scales.py](scales.py) uses $M_4=2.435\times10^{18}$ GeV, $H_0=67.4$ km/s/Mpc, $T_0=2.7255$ K and $g_{s0}=3.91$ with the approximate standard neutrino entropy correction. These choices require a present curvature radius of at least 62.9 Gpc. The illustrative high-temperature counts $g_\rho=g_s=106.75$ are held fixed. Real counts change with temperature, including around tens of GeV. If both counts scale together by a factor $f$, $Q_{\min}$ scales as $f^{-1/12}$.

The curvature tolerance and physical length are scenarios. The physical scale of the source has not been fixed. Formal minimum lengths can cross the regime of validity of the model or thermodynamic assumptions. The calculation assumes a continuous closed geometry with a viable subsequent history through today. It does not model that history, infer the temperature from data, test light-element abundances or fit observations. Running `python -I -B scales.py` checks the formulas against direct entropy and volume calculations.
