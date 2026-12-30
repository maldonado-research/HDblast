# What powers the four-level field?

[Study](README.md) · [Launch code](launch.py) · [Wall ledger](wall.csv) · [Iterations](passes.csv) · [Release ledger](states.csv) · [Energy bounds](budget.md)

## From radius two to four

Use the [existing coupled action and subtraction](../HDBLAST_PAIR_20261229/model.md) and the same classical [Einstein and scalar evolution](../HDBLAST_PAIR_20261229/wall.py). In AdS units the surface has line element $-d\tau^2+R^2d\Omega_3^2$ and $d\eta=d\tau/R$. The classical bulk pulses, emitter data and initial shell are the same input B for both drives. Each run begins in its own approximation to the joint ground of the pump and field at coupling 10. The 30 real oscillators now participate from the start. Holding incident data fixed leaves the absorbed energy free to differ.

Let $\Phi$ be the common classical trace. Retain one homogeneous quantum pump $Y$, with momentum $P$, and all $n^2$ scalar oscillators of each frequency $n=1,\ldots,4$. In conformal time use

$$
\begin{aligned}
 H_0(g)&=(P^2+Y^2-1)/2+
 \tfrac12\sum_{n,i}(\pi_{ni}^2+\omega_n^2 q_{ni}^2-\omega_n),\qquad
 \omega_n=\sqrt{n^2+g^2Y^2},\\
 A&=\tfrac12R^2[|\Phi|^2/(0.0055)^2-1]_+^3(Y-Rb)^2,\qquad
 H=\langle H_0(10)+A\rangle-G.
\end{aligned}
$$

Here $G$ is the numerical joint ground energy. The frequency subtraction exerts a force on the pump. The ground subtraction sets zero added stress at launch. The centered drive has $b=0$ and the offset drive $b=1$. The control skips this driven interval, keeping the ground for the same release. It uses the two endpoint geometries separately for the [clock checks](budget.csv). It is a preparation control without an independent incident wave history.

The backreaction uses $\rho_q=10^{-4}H/R^4$ and $p_q=10^{-4}(H-R\langle\partial_R A\rangle)/(3R^4)$. This feeds both the pressure equation and the trace dynamics via the opposite interaction force. With total matter density $\rho$ and pressure $p$ above tension, $s=1.125+\rho$, $k=\dot R/R$, signed wall flux variable $j=-\dot\Phi\cdot\partial_\perp\Phi$ in the code convention, and normal pressure $P_\perp$, the junction and mass tests are

$$
 k^2=s^2-1-R^{-2}+m/R^4,\quad
 \dot k=R^{-2}-2m/R^4-3s(\rho+p)-2P_\perp,\quad
 \dot m=-4R^4(sj+kP_\perp).
$$

The orientation uses $\frac{d}{d\tau}(\rho R^3)=2R^3 j-3pR^2\dot R$. Positive $j$ feeds the wall. These are local flux, normal force and work accounts. The inward and outward columns split the proper trace work on the added sector by sign. They cannot measure a particle escape fraction at infinity.

The fixed point alternates the classical solution with a unitary update using the resulting $R,\Phi$. The first two pump moments and the added energy are fed back on the next pass. Stop when their largest absolute table change is below $10^{-8}$ and the endpoint time changes by less than $10^{-10}$. The [passes](passes.csv) include the rejected iterates. A small residual is a numerical check and gives no existence or uniqueness theorem.

Two work identities are checked with the coupling off the trace at radius four. The conformal endpoint obeys $H\simeq W_{\rm trace}+W_R$ and the proper endpoint obeys $H/4\simeq\mathrm{inward}-\mathrm{outward}+\mathrm{pdv}$. The accumulated signed pressure contribution pdv uses $(R\langle\partial_R A\rangle-H)dR/R^2$. Endpoint values use cubic interpolation to $R=4$. The residual columns also check the time component of the junction, the mass and intrinsic conservation laws along the path.

## Release and readout

After radius four use the [separate radiation continuation](budget.md). Reduce $g$ as $10\cos^2(\pi t/0.30)$ over $0\le t\le0.15$, with $t$ measured from the start of release. The [work integral](../HDBLAST_PROBE_20261229/switch.py) uses $\langle\partial_g H_0\rangle\,dg$. The ground calibration changes from $-G$ to zero, so the release cost $W$ equals the integral plus $G$. At its end, pump energy $K$ and free energy $E=\sum_n E_n$ satisfy $K+E=H+W$ up to **defect**. In the input table **pump4** and **chi4** partition $G+H$ at radius four, while **E4** means the fourth multiplet after release. The pump purity and largest reduced eigenvalue **top** measure its correlation with the whole field.

The field is then left unmeasured for a delay $d$. A separate spring imposes a weak local quartic. Its [work slope](work.md) describes the subsequent change in $E$. The release cost and the probe work refer to different operations. The horizon and reserve bounds rely on converting other wall energy into a clock and replacing bulk waves by vacuum. Those operations have no dynamical derivation here. No energy is attributed to a thermal bath by counting quanta alone.
