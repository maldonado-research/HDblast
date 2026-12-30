# Two moving shells with returning particles

[Study](README.md) · [Ray solver](streams.cpp) · [Run and compare](run.py) · [Independent absorbing solution](front.py) · [Endpoints](dust.csv) · [Histories](paths.csv)

## Prescribed launch and boundary rules

Use the [two-boundary HDblast equations](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md) with unit AdS length, $G_{ab}-6g_{ab}=6T_{ab}$, a vacuum core, one spherical emitter and a receiver facing two identical gaps. In each gap the source proper age $u$ labels outward light cones. Initial emitter radius $s=1.8$, velocity $y=s'=0$, receiver radius $R=2$, $\rho=0$ above tension, mass parameter 8 and zero radiation in transit are the same as in the [scalar launch](../HDBLAST_SUPPLY_20261230/checks.md).

The [source program](launch.csv) records three inputs against proper age from the 1,280-cell scalar run with the direct quantum drive disabled. They are net luminosity $L=s_{\rm wave}^3 J_{\rm wave}$, the emitter pressure ratio $w=p_e/\Sigma$ and the rate $Q$ of outward internal charge per unit solid angle. $Q=s_{\rm wave}^3\sum W_i\times F_i$ uses the surface trace and force. The [capture](capture.py) reruns the archived solver with extra diagnostics. [Reduction](input.py) samples every fourth step. The resulting functions are linearly interpolated. The emitting gas shell is programmed in advance with these inputs. It has a different material law from the scalar shell, and its radius, acceleration and gravity respond to the returning gas.

The emitter puts out the specified fresh luminosity and specularly reflects all returning particles without local energy loss. Thus in the instantaneous emitter frame the total outward power $L_+=L+L_-$ includes the returning power $L_-$. Net flux and normal pressure are $J_s=L/s^3$ and $P_s=(L+2L_-)/s^3$. Net power is fixed, while the normal force must be solved for. [Matching both at onset is impossible](onset.md) for radial particles.

The receiver returns fraction $f$ of the incident energy in the same local frame, instantly and symmetrically. The absorbed energy goes into surface radiation with $p=\rho/3$ above tension. This equation of state makes no temperature or equilibration assumption. The same fraction of the incoming internal charge is reflected. Charge is a passive additive label on geodesics with no electromagnetic field, rest-energy floor or prescribed charge quantum. Each fresh pulse element can carry its specified ratio $Q/L$ for $L>0$. Both inputs vanish at zero. This tests transport of a label and leaves a microscopic carrier model open.

## Propagation with gravity

Write $h=1+r^2-m/r^2$, $H=ah$ and use

$$
 ds^2=-a^2h\,du^2-2a\,du\,dr+r^2d\Omega_3^2,\quad
 T=r^{-3}\left[L_+(u)\,du^2+B(u,r)(dr+H\,du/2)^2\right].
$$

The two terms are nonnegative null streams, interacting through gravity. The radial Einstein constraints, the mass equation at fixed radius and separate conservation give

$$
 a_r/a=2B/r^2,\quad m_r=2hB,\quad
 m_u=-4L_+/a+ah^2 B,\quad
 B_u=(H/2)B_r+H_r B .
$$

In particular $H_r=2a(r+m/r^3)$. At either boundary with radial proper velocity $V$, $\beta=\sqrt{h+V^2}$ and clock rate $C=a(\beta+V)$, the outward and inward intensities are $L_+/(r^3 C^2)$ and $B(\beta+V)^2/(4r^3)$. Their difference is the flux and their sum the pressure.

Let $v$ label a returning ray by the emitter age on the light cone where it departed the receiver. For $x(u,v)$ its radius and $D=x_v$, differentiating $x(v,v)=R(v)$ gives

$$
 x_u=-H/2,\qquad D_u=-H_r D/2,\qquad D(v,v)=R'(v)+H_R(v)/2 .
$$

Along that ray $B D^2=f L_+(v)$ by conservation and the reflecting boundary. Thus the radial equations in the active part of the gap are

$$
 a_v=2a\,\frac{fL_+(v)}{D x^2},\qquad
 (am)_v=2a(1+x^2)\frac{f L_+(v)}{D}.
$$

Between the source and the first return front $B=0$. At a source crossing $x(u,v_*)=s(u)$ the label rate is $v_*'=(b+y)/(2D)$. The received power and charge rates are

$$
 L_-=fL_+(v_*)(v_*')^2,\qquad Q_-=fQ_+(v_*)v_*',\qquad Q_+=Q+Q_- .
$$

Power has a crossing-rate factor and a frequency shift. Charge has only the crossing-rate factor. Both rates vanish before the first crossing.

## Shell motion, work and checks

At the source put $A=\sqrt{1+s^2+y^2}$, $b=A-2s\Sigma$, $a_s=1/(b+y)$, $m_s=s^2(A^2-b^2)$, $p_e=w\Sigma$. Integrate

$$
 s'=y,\quad y'=A[(3bp_e/s-P_s)/\Sigma-2\Sigma]-s,\quad
 \Sigma'=-L/s^3-3y(\Sigma+p_e)/s .
$$

At the receiver $\sigma=9/8+\rho$, $k^2=\sigma^2-1-R^{-2}+m_R/R^4$ with positive root, $C=a_R R(\sigma+k)$, $I=L_+/(R^3C^2)$, $j=(1-f)I$ and $P=(1+f)I$. Evolve

$$
 \tau'=C,\qquad R'=CRk,\qquad \rho'=2Cj-4Ck\rho .
$$

The following balances are integrated separately and compared with the constrained solution,

$$
 m_s'=-4(bL+ys^3P_s),\quad m_R'=-4CR^4(\sigma j+kP),\quad
 k'=C(R^{-2}-2m_R/R^4-4\sigma\rho-2P),
$$

$$
 (s^3\Sigma)'=-L-3s^2yp_e,\qquad
 (R^3\rho)'=2CR^3j-\rho R^2R' .
$$

All extensive quantities use unit solid angle. Receiver energy and expansion work count two faces. Receiver incident and returned powers, bulk pressure integrals and charges count **one**. The integrated normal load is the area times pressure integrated in the local wall frame. It is not a globally conserved vector momentum. Rays stay in the gap or reach the walls. No permanent escape to an asymptotic region is inferred.

For an independent transport check $\int_s^R\sqrt B\,dr=\int_{v_*}^u\sqrt{fL_+(v)}\,dv$ changes at rate $\sqrt{fL_+(u)}-\sqrt{L_-}$. Use lower limit zero before first return. Replacing the integrand by $fQ_+$ in label space gives the charge in transit. Together with cumulative charge into the receiver it equals the injected charge.

## Numerical method

The [solver](streams.cpp) evolves shell and inward-ray data by an explicit trapezoidal predictor and corrector. Each time step adds one ray. Radial trapezoids in $v$ evolve $a,am$ from the inner junction. Six iterations close the last endpoint with a check on $D(v,v)=CR(\sigma+k)/2$. The crossing is linearly interpolated between ray labels. The one bracketing ray already past the source is continued briefly using the source-side limit of the gap metric. This is numerical interpolation, with no particle injected from the core. Radii stay ordered, $D>0$, $h>0$ and $b>|y|$ are checked. The clock and return are solved inside each trajectory. No future measured return or wave metric is fed back.

Run the absorbing case, half reflection and perfect reflection. Fit a fourth constant $f$ by bisection on $[0.5,1]$ for 19 iterations using the 2,064-step receiver endpoint. Freeze that value for the later runs. This is one calibration to the wave radius, with no assertion of uniqueness. The coarse run skips alternate launch knots. The 4,128 and 8,256 steps use every knot and then two steps per knot. The initial linear segment of the discrete program has $L\propto u$ instead of the smooth wave law $L\sim u^2$. The [opening analysis](onset.md) concerns the underlying smooth problem.

In the 8,256-step runs, peak mass and expansion-rate defects stay below $10^{-8}$. The relative difference between adjacent ray spacings and trapezoids of $D$ stays below $1.5\times10^{-7}$. [Independent integration](front.py) with $B=0$ gives first possible return age 0.2224506223. Before that event the source histories agree across reflection laws. The absorbing control recovers the independent final radius to within $10^{-8}$. Increasing to 16,512 steps changes the fitted final radius by about $5.4\times10^{-10}$ and velocity by $2.8\times10^{-9}$ with the same input. Such stability checks do not bound errors of the launch data or certify a continuum solution.
