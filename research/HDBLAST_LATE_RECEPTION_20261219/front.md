# The first effect of the changed power on the receiver

[Study](README.md) · [Leading coefficients and checks](front.py) · [Propagation](receive.py)

The receiver already contains radiation when it first sees the emitter's response to a returning tide. With a matched change of the local drive, the incoming power per area changes at fifth order in the receiver's elapsed proper time. The deposited density and the induced electric Weyl tide change at sixth order. The tide divided by the density contrast has a finite leading ratio fixed by the spherical geometry.

## Which histories are compared?

Take the physical history minus the history in which an extra modulation at the emitter cancels the return's change of local power at equal emitter age. Keep the same wall law and all earlier data, including the gravitational disturbance already on its way to the emitter. The matching is the linear [power inversion](../HDBLAST_FIRST_ECHO_20261219/inverse.md) with opposite sign in the compensated history. On subtraction, the only new drive is the positive-sign local mimic, with zero incoming difference at the emitter through this interval. The new disturbance cannot make a second complete circuit by the [causal bound](../HDBLAST_FIRST_ECHO_20261219/clock.md).

The calculation isolates the part reproducible by changing the drive. Other effects of the returning tide remain in **both** histories. The comparison does not remove the gravitational reaction associated with a change of emission. All results concern linear harmonic coefficients at fixed degree, under smooth one-sided expansions and regular null coordinates.

Use $u$ for the background emission label, $t=u-u_*$ since first return at the emitter, and $s$ for wall proper time since reception of the ray labeled $u_*$. Write $T_i(x)=x^i/i!$. Suppose the change in local emitted power per physical area at equal material age is
$$
 \Delta J_{\rm age}=L_m T_m(t)+O(t^{m+1}).
$$
For the [first echo](../HDBLAST_FIRST_ECHO_20261219/leading.md) with unit initial angular drive, $\ell=2$, $m=5$ and $L_5\simeq0.0030861924$. All formulas below retain $m$ so that a vanishing first coefficient can be handled with the first nonzero one. The formulas do not compare histories having different early wall physics.

## The measured coefficients

Use the [wall conventions](../HDBLAST_RECEIVER_TIDES_20261219/wall.md). The two incident gaps are identical. Let $e=9/5$, $A=\sqrt{1+e^2}$, $c=A/e$, $b=A-2e\Sigma$ for emitter density $\Sigma$, and $L=\ell(\ell+2)$. Denote wall radius, density and expansion rate per direction by $r,\mathscr R,J$. Set $N=r(J+9/8+\mathscr R)/b$. A star on background values means evaluation on the ray $u_*$, so $t=\chi s+O(s^2)$ for $\chi=1/N_*$. Define
$$
 q_* = L_m(e/r_*)^3\chi^{m+2},\qquad
 A_*^{\rm tide}=-\frac{24eL_m}{5b_*}
 \sqrt{\frac{r_*}{e}}\left[1-(e/r_*)^{5/2}\right]\chi^{m+3}.
$$
Here $q_*$ denotes the **one-face** flux coefficient, distinct from the emitter's density variable $q$. Write $\mathcal T=A_*^{\rm tide}$. Use $Q$ for the total incident flux from both faces and $\delta_{\rm geo}$ for the change of deposited density at equal geodesic proper time. The other amplitudes below likewise denote differences. The two null tidal coefficients $W_\pm$ use $U\pm n$, with $U$ the timelike unit normal to the emission cuts and $n$ the wall normal pointing out of the gap. Each trace-free angular coefficient multiplies the trace-free Hessian on the unit sphere with both indices down.
$$
 \boxed{\begin{aligned}
 \Delta Q_{\rm geo}&=2q_* T_m(s)+O(s^{m+1}),&
 \delta R^{(4)}_{\rm geo}&=-12q_* T_m(s)+O(s^{m+1}),\\
 \delta_{\rm geo}&=2q_* T_{m+1}(s)+O(s^{m+2}),&
 W_\pm&=\mathcal T T_{m+1}(s)+O(s^{m+2}),\\
 \mathcal E_4&=\tfrac14\mathcal T T_{m+1}(s)+O(s^{m+2}),&
 S_{\rm geo}&=-\tfrac12\mathcal T T_{m+2}(s)+O(s^{m+3}),\\
 P_{\rm geo}&=-2q_* T_{m+2}(s)+O(s^{m+3}),&
 M_{\rm geo}&=-2q_* T_{m+2}(s)+O(s^{m+3}).
 \end{aligned}}
$$
Here $P_{\rm geo}$ is the conformal part of the spatial metric, $S_{\rm geo}$ is the shear potential, and $M_{\rm geo}$ is three times the momentum density potential. The spatial scalar curvature is $4(L-3)P_{\rm geo}/r^2$. For nonzero $L_m$ the normalization drops out of
$$
 \lim_{s\downarrow0}\frac{\mathcal E_4}{\delta_{\rm geo}}
 =-\frac{3e\chi}{5b_*}\left(\frac{r_*}{e}\right)^{7/2}
    \left[1-(e/r_*)^{5/2}\right].
$$
This is a local consistency check on the two harmonic coefficients. A different origin for the same drive gives the same ratio.

## How the flux reaches the wall

Put $j=3c-e/A-8\Sigma$ and $f=L_m/\Sigma_*$. The emitter drive difference starts with $fT_m(t)$ because changes of state require at least one time integration. Use $U_1=fT_{m+1}(t)$ and $U_2=fT_{m+2}(t)$. In this section $\simeq$ keeps the indicated order with an error one power higher. The [surface equations](../HDBLAST_UNEVEN_LAUNCH_20261219/evolution.md) give
$$
 q\simeq-U_1,\quad b_K\simeq U_1,\quad
 \theta\simeq-3cU_1,\quad \nu\simeq3cU_2,\quad T_{\rm age}\simeq U_2/2 .
$$
The core and gap shear profiles near the emitter start at order $m+2$ by integrating their characteristic equations once against these changes. This uses zero **difference** data on $u_*$. The older waves on that cut are present in the common history.

Use affine length $x$, bulk radius $R=e+bx$, $p=b/R$, wall position $X=(r-e)/b$ and angular displacement $D$ along the ray. Denote the gap perturbation of the time-time metric function by $\mathfrak m$ to distinguish it from the power index. Radial integration gives
$$
 \begin{aligned}
 \mathfrak m&\simeq-3x f T_m(t),& \psi&\simeq-3px U_1/2,& I&\simeq-3e U_1/(2R),\\
 w&\simeq3x(1+bx/(2e))U_1,& V&\simeq3x U_1/(2eR),&
 D&\simeq3X U_1/2 .
 \end{aligned}
$$
For example $\mathcal A=\psi-Lh/3\simeq-3px U_1/2$, so $6(\mathcal A_{ux}+p\mathcal A_u)\simeq-9p fT_m(t)$ gives the displayed $\mathfrak m$ from its radial equation. The displacement follows from $D'=N^2\alpha-(\mathfrak m+H_xD)/2$ with the wall lapse change $\alpha=M-I+pD$. Thus $\alpha\simeq3U_1/2$. The two contributions of order $m+1$ to $P=\psi+pD$ cancel.

Here are details of the order counting at the new wedge of returning rays. On the earlier part of each outgoing ray the transport equation for $G=h_x$ has sources of order $m+1$, so $G=O(t^{m+2})$. The new wedge has width $O(t)$. Within that wedge, terms induced by $G$ in $\psi,I,w,V$ are bounded by $O(t\sup|G|)$ by radial integration. The displacement, momentum and stress equations gain a time integral. The density formula (3) of the wall calculation has its only terms of order $m$, $-\mathcal A'$ and $p\mathfrak m/2$, cancel. Consequently the boundary condition
$$
 G_{\rm wall}=\frac{2}{N^2}\left[V+(D-w+N\Pi)/r^2\right]
$$
and transport bound the supremum of $G$ on the wedge by $O(t^{m+1})+O(t\sup|G|)$. In this estimate $\Pi=0$ for the perfect fluid or evolves by the [finite-rate gas equation](../HDBLAST_RECEIVER_TIDES_20261219/gaswall.md). Absorbing the last term gives the radial expansions above. Their leading terms in $V+(D-w)/r^2$ cancel. The boundary condition and transport then improve $G$ to $O(t^{m+2})$ throughout. Thus $S=Nr^2G-\Pi=O(t^{m+2})$, $\delta=O(t^{m+1})$ and $M=O(t^{m+2})$, even for $\mathscr R_*>0$.

The clock correction satisfies $T'=N\alpha$, hence the label lag $T/N\simeq3U_2/2$. Away from the wedge the characteristic equation $(\partial_u-H\partial_x/2)G=V_x+H_xG/2$ gives $G\simeq3U_2/(2R^2)$. Integrating from the emitter, where $h_0=O(t^{m+3})$, gives $h_{\rm wall}\simeq3XU_2/(2er)$. The new wedge changes this integral only at order $m+3$.

Conservation of null dust gives $Q_0=2\Sigma j(e/r)^3/N^2$. At order $m$ the only change is the local power term $Q_0\Delta J_{\rm age}/(\Sigma j)$. The two powers of $\chi$ come from the energy and the arrival rate. The additional $m$ powers convert the argument of $T_m$. For the fractional split in [the metric solver](receive.py), the leading terms of each part in the emission label are
$$
 \begin{aligned}
 {\rm source}&\simeq fT_m(t)/j_*,&
 {\rm redshift}&\simeq-2U_1,\\
 {\rm sample}&\simeq(j_*-8\Sigma_*)U_2,&
 {\rm beam}&\simeq\left[6\Sigma_*(e/r_*)^3+
                 \frac{3L X_*}{2er_*}-3c\right]U_2 .
 \end{aligned}
$$
Indeed the frequency term starts with $-q-2\alpha$ and the sampling term is $(8\Sigma-j)(T_{\rm age}-T/N)$. The area term is $-3P_{\rm geo}+Lh_{\rm wall}-\nu$, using the spatial response below. These are separate leading terms. Subleading source terms still enter the sum.

## Curvature transport and the role of existing radiation

Use equation (3) of [the curvature derivation](../HDBLAST_RECEIVER_TIDES_20261219/weyl.md), writing $p$ for the outgoing expansion and $b_l=-(1+R^2-\mu/R^2)/(bR)$ for the other expansion. On a fixed affine cut, $\sigma=R^2G$, $\zeta=I$, $\beta=2(R^2V-w)$. Through order $m+1$ we have
$$
 \sigma=0,\quad \beta=-3xU_1,\quad \psi=p\beta/2,\quad
 \delta b=p\zeta,\quad \partial_x\beta=p\beta+2\zeta,\quad
 \partial_x\zeta=-p\zeta .
$$
Thus the mixed trace-free curvature $y$ vanishes to this order by spatial Gauss. With $\mathcal M=\mu/R^4$, use $\partial_x b_l-pb_l=2/R^2-4\mathcal M$ in the other optical trace and vector equations. One obtains
$$
 (\partial_x+3p)\bar v=16\mathcal M\zeta,\qquad
 (\partial_x+3p)(\bar v-8\mathcal M\beta)=0 .
$$
At $x=0$ the second optical trace variation is $(-c-2\Sigma_*-b_* /(2e))U_1$, so the transported combination starts with $16\Sigma_* U_1$. The opposite null tide $z$ at the emitter is of order $m+2$ or higher by the [quiet difference core](../HDBLAST_UNEVEN_LAUNCH_20261219/core.md) and [near-emitter matching](../HDBLAST_UNEVEN_LAUNCH_20261219/gap.md). Specifically the drive terms in $b_K+q$ and $\theta+3cb_K$ cancel at first integration order, the two shears are $O(t^{m+2})$ and the core curvature vector is $O(t^{m+3})$. The spherical dust already present only changes the smooth background coefficients. Hence
$$
 (\partial_x-p/2)z=-12\Sigma_*(e/R)^3 U_1+O(t^{m+2}).
$$
The explicit dust term proportional to $\rho\sigma$ starts one order later. Integration with factor $R^{-1/2}$ gives $W_-=z/N^2$ at the wall as displayed above. The transported mass term matters in deriving the radial cancellation even though it disappears from this final integral.

Now denote wall proper-time derivatives by dots. We have $S_{\rm geo}=S-T$, $P_{\rm geo}=P-JT$ and $M_{\rm geo}=M+4\mathscr RT$. Conservation and scalar Gauss give
$$
 \begin{aligned}
 \dot\delta_{\rm geo}+4J\delta_{\rm geo}
 +\tfrac43\mathscr R\,\Theta-L M_{\rm geo}/(3r^2)&=\Delta Q_{\rm geo},\\
 -24\mathscr R\delta_{\rm geo}-6\Delta Q_{\rm geo}
 &=4(L-3)P_{\rm geo}/r^2+8J\Theta+2\dot\Theta,\qquad
 \Theta=3\dot P_{\rm geo}-LS_{\rm geo}/r^2 .
 \end{aligned}
$$
These yield the density and spatial metric coefficients in succession. The transformed momentum law reads
$$
 \dot M_{\rm geo}=-3JM_{\rm geo}-\delta_{\rm geo}+3Q_0T+
                 2(L-3)\Pi/(3r^2).
$$
The time shift term contributes too late to affect the leading momentum.

Finally use the wall identities
$$
 \begin{aligned}
 W_+-W_-&=-4(M_{\rm geo}+4\mathscr R S_{\rm geo}+\dot\Pi-J\Pi),\\
 \mathcal E_4&=(W_++W_-+6y)/8+2\mathscr R\Pi
            =(-\dot S_{\rm geo}-P_{\rm geo}+J S_{\rm geo})/2 .
 \end{aligned}
$$
They give the common tide at order $m+1$ and the stated shear. For the gas quadrupole $\dot\Pi+(2J+\Gamma)\Pi=-2(M_{\rm geo}+4\mathscr R S_{\rm geo})/5$. Put $C=q_*+\mathscr R_*\mathcal T$. The pre-existing radiation enters already in this leading stress source. For any fixed finite rate and $\ell=2$ we find
$$
 \Pi=\tfrac45 C T_{m+3}(s)+O(s^{m+4}),\qquad
 W_+-W_-=\tfrac{24}{5} C T_{m+2}(s)+O(s^{m+3}).
$$
The perfect-fluid null difference instead starts with $8C T_{m+2}(s)$. This comparison holds for a prescribed leading local drive. Higher terms of the actual echo power can themselves depend on the wall model.

## Numerical checks

Run `python3 -I -B front.py` for 72 exact rational substitutions in the radial equations and a separate fourth-order Runge–Kutta calculation of the wall and the first inward ray. The inputs include the earlier first-light radius and return label. The benchmark gives $r_*\simeq7.47206706$, $\mathscr R_*\simeq0.000346640$, $\chi\simeq0.13908761$, $q_*\simeq4.3444750\times10^{-11}$, $\mathcal T\simeq-4.3764399\times10^{-9}$ and $C/q_*\simeq0.965081$. The tide-to-density ratio tends to $-12.59197$. These values use the given harmonic conventions and dimensionless units.

Run `python3 -I -B front.py --compare` in the full research tree with NumPy to compare the series against the metric solver, using unit marker rate and free streaming. The table gives the direct response divided by its leading term at 31 nodes per coordinate. The rows use emitter intervals and evaluate the predictions in receiver proper time.

| $t$ | Total flux | Density | Electric Weyl | $P_{\rm geo}$ | $\Pi$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.005 | 0.88085 | 0.88777 | 0.92639 | 0.89619 | 0.89889 |
| 0.0025 | 0.93885 | 0.94250 | 0.96270 | 0.94693 | 0.94836 |
| 0.00125 | 0.96903 | 0.97090 | 0.98123 | 0.97317 | 0.97388 |

The maximum ratio change from 23 to 31 nodes in the eleven checked quantities was below $0.00007$ in this run. Very small absolute amplitudes make this test sensitive to the stopping tolerance of the iterations. The solver rescales the short-interval source before inversion and computes the difference directly. These local checks provide neither a rigorous numerical error bound nor observational evidence for a blast.
