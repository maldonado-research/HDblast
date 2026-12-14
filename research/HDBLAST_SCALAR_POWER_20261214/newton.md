# Independent evolution in Newtonian gauge

[The forward check](newton.py) uses a scalar field, a perfect radiation fluid and constant drag on the [same four-dimensional GR background](history.py) as the [backward response](power.py). It follows all auto- and cross-covariances, using different metric variables and a different direction of integration. The checks below test the perturbation calculation. Both methods assume the same physical sources and thermal normalization.

## Initial slice

Write the Newtonian metric with lapse perturbation $\Psi$ and spatial factor $a^2(1-2\Psi)$, assuming zero anisotropic stress. Use the momentum convention $\delta T^0{}_{i,r}=\partial_iQ$. Let $F$ perturb the scalar, $D$ the radiation density $w$, $u=\dot\phi$, $V_{,\phi}=-mz$ and $\kappa=k/a$ in model units. Use $P$ for the perturbation of the normal scalar velocity in flat gauge. The field velocity in the Newtonian calculation is instead the coordinate derivative $v=\dot F$.

On the initial flat slice the total density and momentum perturbations are $E=uP-mzF+D$ and $q=Q-uF$. The constraint fixes the Newtonian potential. The time shift $t_{\rm N}=t_{\rm flat}+T$ gives

$$
 \Psi=-3(E-3Hq)/\kappa^2,\qquad T=\Psi/H,
$$

$$
 X_{\rm N}=(F-uT,\ P-\dot u T+u\Psi,\ D-\dot w T,\
 Q+4wT/3,\ \Psi)^{\mathsf T}.
$$

Apply this linear map to both sides of each initial covariance. Assigning a new diagonal covariance directly in Newtonian variables would change the state.

## Equations and forcing

Now all perturbations are in Newtonian gauge. In the constant-drag case the equations have the form of the [DSWIM system, Eqs. 11–14](https://arxiv.org/abs/2606.23518) with our units and momentum convention,

$$
\begin{aligned}
 \dot\Psi &= -H\Psi-3(Q-uF),\qquad \dot F=v,\\
 \dot v &= -(3H+g)v-(\kappa^2+m^2)F+4u\dot\Psi+(2mz-gu)\Psi+\xi,\\
 \dot D &=-4HD+\kappa^2Q+4w\dot\Psi+2guv-gu^2\Psi-u\xi,\\
 \dot Q &=-3HQ-D/3-4w\Psi/3-guF .
\end{aligned}
$$

For drift matrix $M$ and shared impulse $b=(0,1,-u,0,0)^{\mathsf T}$, the driven covariance per logarithmic wavenumber obeys

$$
 \dot C=MC+CM^{\mathsf T}+
 \frac{g\,\kappa^3\theta(w)}{6\pi^2\ell^{3/2}}bb^{\mathsf T},
 \qquad \ell=\bar M_4 L,\qquad \theta(w)=TL/\sqrt{\ell},
$$

where $T$ in this equation is temperature. The source makes no direct impulse in total density or momentum. The two initial-state covariances follow the same equation without forcing. The solver removes constant prefactors during integration and restores them at the end. The extra field occupation multiplies the vacuum result by twice the initial Bose occupation.

The final readout is the variance of $\mathcal R=\Psi-H(Q-uF)/(u^2+4w/3)$. Each final covariance is checked against the constraint

$$
 u(v-u\Psi)-mzF+D-3H(Q-uF)+\kappa^2\Psi/3=0.
$$

Evolving $\Psi$ avoids dividing by a very small $\kappa^2$ after horizon exit.

## Numerical comparison

For input 0-16384 at matching parameter $n=7$, follow the pivot from $\kappa/H=5$ to $.001$. Each row uses a fixed trial length. The entries are contributions to dimensionless curvature power.

| $m$ | $g$ | Length in m | Driven noise | Initial vacuum | Initial fluid | Extra field occupation |
|---:|---:|---:|---:|---:|---:|---:|
| .03 | .01 | 1e−8 | 2.20831e−43 | 8.64063e−55 | 1.41577e−49 | 6.53250e−43 |
| .02 | .03 | 7.46e−31 | 1.92507e−9 | 1.75261e−10 | 6.01647e−16 | 1.31411e−9 |
| .02 | .30 | 3.175e−30 | 2.09490e−9 | 4.77460e−12 | 4.50407e−15 | 2.11232e−10 |

In a local comparison on the same background, all twelve contributions agreed with the backward calculation to relative differences below $10^{-8}$. This precision measures agreement of the implementations. It does not quantify the physical uncertainty in the background, initial state, drag or noise.
