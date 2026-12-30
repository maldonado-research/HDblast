# What can the wall learn from two moving reflectors?

Two freely moving test bodies can, in principle, reveal the sign of the bulk stress trace from echo times recorded on a round wall. The key is to launch them with **different tangential speeds**. The bodies need no clocks or prescribed positions in the gap. The experiment assumes that the wall can launch massive probes, illuminate them and detect their scattered signals. These capabilities are additional to the HDblast matter model.

## Geometry from the wall

Work on the smooth side of one of two identical gaps, excluding the shell's delta function. Use AdS units and $G_{ab}-6g_{ab}=6T_{ab}$, with the cosmological constant on the geometric side. The normal $n$ points from the wall into the gap. For a unit angular vector $i$ define

$$
A=R_{0n0n},\qquad C=R_{nini},\qquad P=T_{nn},\qquad L=T^a{}_a .
$$

Empty AdS has $A=1,\ C=-1$. Since $R_{nn}=-A+3C$ and $\mathcal R_5=-20-4L$, the normal Einstein equation gives

$$
2L=A-3C+6P-4.
$$

Suppose the wall knows its radius $R$, matter density $\rho$ and pressure $p$ above tension as functions of proper time. Write $\sigma=9/8+\rho$, $k=\dot R/R$ and $M=m/R^4$. The junction and expansion equations give the signed normal acceleration $a$ and normal stress

$$
a=3(\rho+p)-\sigma,\qquad M=k^2+1+R^{-2}-\sigma^2,\qquad
2P=R^{-2}-2M-3\sigma(\rho+p)-\dot k .
$$

## Measuring a trajectory

Let the entire wall emit a short spherical flash at proper time $t_-$ and record the first scattered light from a particular probe at $t_+$. In a regular round patch the fastest return to the wall is radial. Synchronized receivers covering the wall can identify the arrival even if the probe moves in angle. Assume distinguishable instantaneous scattering, negligible recoil and backreaction, and no competing paths or intervening interfaces. Successive flashes assign each scattering event radar coordinates

$$
T=(t_++t_-)/2,\qquad h=(t_+-t_-)/2 .
$$

Radial null lines have $T\pm h$ constant. The metric takes the form

$$
ds^2=e^{2F}(-dT^2+dh^2)+e^{2G}d\Omega_3^2,\qquad F=\ln\Omega,\quad G=\ln r .
$$

At $h=0$ the wall clock and junction conditions give $F=0$, $G=\ln R$, $F_h=a$ and $G_h=-\sigma$. The one-sided curvatures there are

$$
A=F_{hh},\qquad C=-G_{hh}-\sigma^2-a\sigma .
$$

Here $F_{TT}=0$ on the wall and $C=-\operatorname{Hess}(r)(n,n)/r$ includes the radial connection term $F_hG_h$. Construct a **reference metric** using only the wall history,

$$
F_0=a(T)h,\qquad G_0=\ln R(T)-\sigma(T)h-\tfrac12\sigma(T)[a(T)+\sigma(T)]h^2 .
$$

It has $A_0=C_0=0$ at the wall. It serves as a subtraction and need not solve the field equations.

## Why two speeds suffice

Launch at $T=h=0$ along a great circle with angle $\theta$. Use primes for $d/dT$ and put $u=h'$, $q=\theta'$, $Q=e^{2(G-F)}q^2$. The timelike geodesic equations in wall radar time are

$$
\begin{aligned}
h''&=-(1-u^2)(F_h+uF_T)+Q(G_h+uG_T),\\
q'&=q[(1+u^2)F_T+2uF_h+(Q-2)G_T-2uG_h].
\end{aligned}
$$

Integrate the same equations in the reference metric with identical calibrated launch data. Denote the actual minus reference difference at the same $T$ by $\Delta$. Positions, velocities and accelerations agree at launch. All second derivatives of the metric functions there agree except $\Delta F_{hh}=A$ and $\Delta G_{hh}=-C$. Differentiating once along the path therefore gives

$$
\Delta h'''(0)=-u[(1-u^2)A+QC],\qquad
\Delta\theta'''(0)=2u^2q(A+C),
$$

where the speeds on the right are launch values. For smooth data a timing measurement yields

$$
X(T)=-\frac{6[h(T)-h_0(T)]}{uT^3}=(1-u^2)A+QC+O(T).
$$

Choose $u=1/2$ for both bodies, with $Q_1=0$ and $Q_2=1/2$. Their squared launch speeds are $1/4$ and $3/4$. Then

$$
\widehat A=\tfrac43 X_1,\qquad
\widehat C=2(X_2-X_1),\qquad
\widehat L=\tfrac{11}{3}X_1-3X_2+3P-2 .
$$

Both sampling times can tend independently to zero. Each reference trajectory must be evaluated at the measured midpoint time. If the second probe's angular position is also resolved, $3\Delta\theta/(u^2qT^3)$ tends to $A+C$, providing a check. With that angular measurement the second probe alone suffices, since $X_2\to 3A/4+C/2$.

The signal is cubic in elapsed time. Timing errors in the numerator are amplified as $T^{-3}$, and errors in launch velocity as $T^{-2}$. This is a limiting reconstruction. Finite precision and the ability to create suitable probes are separate issues.

## Why light paths alone leave an ambiguity

Under a smooth round conformal change $\widetilde g=e^{2\omega}g$ with $\omega=\omega_h=0$ on the wall, its metric and extrinsic curvature stay fixed. So do unparameterized null paths, wall arrival times and directions for the same emission and scattering events. Both $F$ and $G$ acquire the same addition $\omega$. Writing $\delta$ for the conformal change and $d=\omega_{hh}$ at the wall gives

$$
\delta A=d,\qquad\delta C=-d,\qquad\delta P=0,\qquad\delta L=2d .
$$

The null launch limit $u^2+Q=1$ likewise makes $X$ sensitive only to $A+C$. The massive probes break this ambiguity because their freely falling trajectories change.

For $L>0$, choosing $d=-L/2$ sets the new trace to zero. The Einstein equations leave the flux $j=T_{0n}$ toward the wall unchanged and change the energy density $E=T_{00}$ to $\widetilde E=E+L/4$. When $0<P\le E$ and $j^2\le EP$, a local particle match exists. Two null streams with velocity components $\pm c$ toward the wall, $c=\sqrt{P/\widetilde E}$, energy densities $(\widetilde E\pm j/c)/2$ and uniformly distributed tangential directions give the required pressure $(\widetilde E-P)/3$ on each angular axis.

This construction changes the bulk density and establishes only a local stress match. It supplies no global particle evolution or second solution of the scalar action. Conversely, a reliably positive $L$ excludes nonnegative mixtures of free on-shell particles because each momentum has nonpositive squared norm. Other sources can carry additional stresses.
