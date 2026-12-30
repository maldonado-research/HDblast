# A finite test with two clocks

[Study](README.md) · [Dynamics](evolution.md) · [Nine wave histories](waves.csv) · [Independent quadrature](check.py)

**Radial particles must pass a test that does not require measuring the relative clock rate point by point.** Mark the beginning and end of an emission interval on the inner shell. Use radial light signals to mark the corresponding two endpoints on the expanding receiver. Integrate quantities measured locally on each shell over its own proper time.

## Inequality

Consider spherical massless particles moving strictly radially through a transparent gap. Allow their gravity, an arbitrary time-dependent return from the receiver, and re-emission or absorption at the source. Each bulk stream is separately conserved. Assume regular timelike walls and increasing outgoing light labels $u$ from emitter to receiver. Use one gap, with cosmological and surface terms excluded from the smooth bulk stress. Define

$$
 L=s^3 J_s,\quad W=R^3(P+j)/2,\qquad
 X=\int_{u_1}^{u_2}\sqrt{[L]_+}\,du,\quad
 Y=\int_{\tau_1}^{\tau_2}\sqrt W\,d\tau ,
$$

where $s,R$ are radii and $J_s,j$ are signed net energy fluxes toward increasing radius in the respective rest frames. $P$ is the receiver normal pressure and $[z]_+=\max(z,0)$. The angular area factor uses three spatial directions along the wall. These square-root integrals are diagnostics, distinct from deposited energy. A negative $W$ already excludes this particle model.

Let $L_+$ be the outward luminosity at the emitter. Radial null transport gives an outgoing stress $L_+(u)\,du^2/r^3$ throughout the gap. This follows from the affine null covector $-du$ and the volume factor $ar^3$ in the [metric](evolution.md). At the receiver the outgoing part has local intensity $(P+j)/2$ because the inward part cancels in that sum. With $C=d\tau/du>0$,

$$
 C^2W=L_+\ge [L]_+,\qquad
 \boxed{Y\ge X}.
$$

Equality holds if none of the outward power is offset by an inward flux at the emitter, up to sets of measure zero. Changing the receiver's reflection law alone cannot make $Y<X$. One needs correctly paired endpoints and calibrated proper units on each wall. A shifted endpoint or an arbitrary undetected extra path can change the test.

In the [nine simulations](waves.csv) from $u=0$ to 0.516, $Y/X$ lies between 0.97234 and 0.97349. On the finest grid without direct drive, $X=0.51164853$ and $Y=0.49750171$. Using the [reduced traces](signals.csv) and separate trapezoids for the two clocks changes every ratio by less than 0.000002. Using $C$ and integrating the receiver data on the emitter time grid changes the full ratios by less than 0.00000002. Neither comparison encloses the continuum error.

For a measured pair $X_m>Y_m$, suppose each true integral differs from its measured value by at most a fraction $\epsilon$ of that measured value. The sign survives all such errors if

$$
 \epsilon < (X_m-Y_m)/(X_m+Y_m).
$$

Across the examples this threshold ranges from about 1.34% to 1.40%. This is a tolerance on the two **integrals**. It does not quantify experimental errors in pressure, velocity, timing or launch calibration. Both local bulk observables and the endpoint identification remain model requirements.

## How much outward power would have to change?

As a diagnostic relaxation, keep radial particles at both boundaries and allow the outward luminosity to change along a ray. Write $p=\sqrt{[L]_+}$, $q=C\sqrt W$ and suppose $Y<X$. The integrated positive decrease in the emitter's luminosity coordinate is bounded below by

$$
 \int [L_+-C^2 W]_+\,du\ \ge D=\int [p^2-q^2]_+\,du
 \ \ge b(X-Y)-\int p[b-p]_+\,du
$$

for any threshold $b\ge0$. Indeed $[p^2-q^2]_+\ge p[p-q]_+$ and $p[p-q]_+\ge b(p-q)-p[b-p]_+$. This is one-sided. An increase elsewhere cannot cancel a decrease. The bound concerns a possible failure of radial transport. It is not evidence for an energy sink in the scalar solution.

The strongest bound of this form is sharp in the relaxed problem with arbitrary nonnegative $q$ of integral $Y$. To see this, remove $X-Y$ units of the measure $p\,du$ from the lowest values of $p$ and set $q=0$ there, $q=p$ elsewhere. Split a threshold level set if necessary. This attains equality. No physical realization of that discontinuous prescription is assumed. For numerical quadrature, split the weight of the last node to compute the relaxed bound. The code checks both the sorted construction and the threshold inequality.

| Drive, 1,280 cells | Lower bound with only the two endpoints paired | $D$ using the full clock map | Net emitted energy |
|---|---:|---:|---:|
| Disabled | 0.0062474 | 0.0293041 | 0.532208 |
| Centered | 0.0062221 | 0.0291220 | 0.531914 |
| Offset | 0.0058626 | 0.0283957 | 0.530453 |

If the mechanism changes the angular distribution, the pressure-to-flux identity itself changes. The [broader particle test](broad.md) then uses the short-time limit with additional assumptions. It does not extend these particular finite numerical bounds to arbitrary particles.
