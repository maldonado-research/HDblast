# A direct test of angular reach in a time-dependent bulk

A light ray confined to the shell covers an angle $\ell$ during a chosen proper time interval. Can a null geodesic travel through the bulk and return to the shell at a larger angular distance in the same interval? **Yes, on the inward branch of these reduced backgrounds.** In 48 numerical comparisons the excess angle $\Delta\chi$ ranges from $1.50\times10^{-13}$ to $9.14\times10^{-9}$ radians. The question here concerns causal paths in a specified metric. It leaves the launch, transmission and detection of physical signals open.

## The comparison

Let $t$ be shell proper time, $a_0$ the contact radius, $\alpha=a/a_0$ and $ds=dt/\alpha$ with $s=0$ at contact. Take the endpoints $s=3.25\pm\delta s/2$ on each background. The shell light angle is $\ell=\int dt/a=\delta s/a_0$. The bulk ray starts at the same emission event and returns at the same final shell time, with its landing angle determined by shooting. Changing the background can also change the elapsed proper time for a given $\delta s$.

For the receiver at $\chi=\ell+\Delta\chi$, shell light needs an extra time $a_f\Delta\chi+O(\Delta\chi^2)$ after the bulk landing at $t_f$. This connects the angular comparison to the [local arrival calculation](local.md), which specifies the receiver angle at the outset.

The table uses the finer incident grids. The prediction $A^2$ uses only the midpoint state, with $A=3a(e+p)$ for shell density $e$ and pressure $p$. The last two columns give the ratio $24\Delta\chi/(\ell^3 A^2)$ for the longest and shortest intervals.

| Signal | $R$ | $A^2$ | Gain in radians at $\delta s=.4$ | Ratio at .4 | Ratio at .0125 |
|---|---:|---:|---:|---:|---:|
| 0 | −.3 | .000218486 | $5.604\times10^{-9}$ | .998595 | .99999863 |
| 0 | +.3 | .000356288 | $9.141\times10^{-9}$ | .998853 | .99999888 |
| 1 | −.3 | .000190909 | $4.896\times10^{-9}$ | .998574 | .99999861 |
| 1 | +.3 | .000310233 | $7.959\times10^{-9}$ | .998893 | .99999892 |

Halving the interval reduces the absolute deviation of this ratio from unity by factors between 3.995 and 4.001 over both input resolutions. This is consistent with a cubic leading gain and a relative correction of second order for centered intervals.

## Background

Use the [scalar and channel control](../HDBLAST_FINITE_CHANNEL_20261213/line.md) with $m=.08$, impedance $Z=1$ and round trip $D=2$. Omit electromagnetic modes and charged matter. Use both prescribed [incident records](../HDBLAST_PAIR_SOURCE_20261213/previous/inputs.zip) from contact through the last sample and zero incident amplitude thereafter. The scalar and channel begin at rest with zero displacement. Partial reflection $R=\pm.3$ changes the sign of the first returning amplitude. The channel includes the energy transmitted past the reflector into a continuing line.

Write $u=\dot\phi$, $v=\alpha u$ and let $\rho$ include all channel energy per physical volume. For $0<s<4$ the scalar experiences the reaction $-h$ with
$$
 h=\alpha^{-4}[v(s)-2R v(s-2)],\qquad
 \dot\rho=hu-4H\rho,\qquad H=\dot a/a ,
$$
where the pre-contact history is zero. Indeed, the outgoing amplitude $P(s)=v(s)-R P(s-2)$ gives
$$
 \alpha^4\rho=\int_0^s P^2\,ds' - R^2\int_0^{s-2} P^2\,ds'\ge 0
$$
with zero integral for a negative upper limit. Both parts of the line have the [same conformal scaling](../HDBLAST_FINITE_CHANNEL_20261213/channel.md), so $e=V(\phi)+u^2/2+\rho$ and $p=-V(\phi)+u^2/2+\rho/3$.

After the input, put $k=3(e+p)=3u^2+4\rho$, $B=1+e-H$ and $L=[b(\phi)u]^2$ using the same port and potential as the scalar control. Then
$$
 \dot e=-L-Hk,\qquad
 \dot H=a^{-2}-2M/a^4-(1+e)k-L,\qquad
 \dot M=2a^4BL .
$$
For the ray geometry reconstruct $M=a^4[H^2+a^{-2}-e(2+e)]$ and compare it with the independently integrated mass. Assume the ray travels through an ingoing Vaidya–AdS region throughout its flight, as in the [local embedding](gr.md), in units of the AdS radius,
$$
 d\sigma^2=-f\,d\nu^2+2\,d\nu\,dr+r^2d\Omega_3^2,\qquad
 f=1+r^2-M(\nu)/r^2 .
$$
On the shell $r=a$, take $d\nu/dt=1/(aB)>0$. With $d\theta=dt/a$, one has $\theta=s/a_0$ from contact and $d\nu/d\theta=1/B$. Thus the shell history labels the mass at every advanced time along the ray. Only a local region of the bulk is needed. The single ingoing flux assumption restricts this construction to the post-input interval with the assumed matter content.

## Two shooting calculations

Choose a great circle with angle $\chi$. First use the physical radius $r$ and let $q=r^2\chi_\nu$, where a subscript denotes differentiation. The null condition, conservation of affine angular momentum and the advanced time geodesic equation give
$$
 r_\nu=\tfrac12(f-q^2/r^2),\qquad
 q_\nu=q[r+(M-q^2)/r^3],\qquad
 \chi_\nu=q/r^2 .
$$
In particular $\Gamma^\nu_{\nu\nu}=f_r/2$ and $\Gamma^\nu_{\chi\chi}=-r$ on the circle. This parametrization needs $M(\nu)$ even though its derivative does not appear explicitly. Shoot from $r=a_i$ by varying $\chi_\nu$ in $B_i\pm.1$ until $r=a_f$. Integrate $\chi_\nu-B$ over advanced time for the direct gain.

For higher accuracy divide the metric by $r^2$, which preserves null paths. Set $w=1/r$, $W=\chi_\nu$, $\mathcal F(w)=1+w^2-Mw^4$. The null geodesic equations become
$$
 w_\nu=(W^2-\mathcal F(w))/2,\qquad
 W_\nu=-(w-2Mw^3)W .
$$
The shell inverse radius $U=1/a$ satisfies $U_\nu=-HB=(B^2-\mathcal F(U))/2$. Use $s=3.25+\delta s(x-1/2)$ for $0\le x\le1$. Then $\nu_x=\ell/B$. Define
$$
 X=(w-U)/\ell^2,\qquad Y=(W-B)/\ell,\qquad
 J=(w+U)[1-M(w^2+U^2)]/2 .
$$
The resulting exact equations are
$$
 X_x=Y+\ell(Y^2/2-JX)/B,\qquad
 Y_x=-(w-2Mw^3)W/B-B_\theta,\qquad B_\theta=a(\dot e-\dot H).
$$
Shoot independently from $X(0)=0$ with $Y(0)$ in $[-.1,.1]$ to enforce $X(1)=0$. Substituting for $Y$ in the gain integral and integrating $X_x/B$ by parts gives
$$
 \Delta\chi=\ell^2\int_0^1\frac{Y}{B}\,dx
 =\ell^3\int_0^1\frac{(J+B_\theta)X-Y^2/2}{B^2}\,dx .
$$
The second form avoids cancellation of the leading odd angular perturbation. It supplies the reported gains. The first form checks the integration by parts.

**Short intervals.** On a smooth background with $B>0$ the limit $\ell=0$ freezes all shell coefficients at the center. There $J+B_\theta=BA$ by the shell equations. Hence $Y_x=-BA$, $X_x=Y$ and the two endpoints give $X=BAx(1-x)/2$. The derivative of $X(1)$ with respect to the initial slope $Y(0)$ is one in this limit, so the local branch continues for small $\ell$. Substitution gives $\Delta\chi/\ell^3\to A^2/24$. Positive $A$ selects the inward side. Neither shooting procedure uses this limit to fix its launch or landing angle.

For centered endpoints, changing $\ell$ to $-\ell$ maps the continued solution to $X(1-x),-Y(1-x)$. The integrand after extracting $\ell^3$ is reflected in $x$, so its integral is even in $\ell$. On a sufficiently smooth background the first allowed correction to $\Delta\chi$ is therefore of order $\ell^5$. This parity refers to a centered angular comparison. A time advance expanded about emission can also have a quartic term.

## Reproduction and accuracy

Run **python -I -B rays.py** from this directory with NumPy and SciPy. The [driver](rays.py) verifies the [shell solver](../HDBLAST_FINITE_CHANNEL_20261213/line.py) digest, uses its input digest check and compares the results against [rays.csv](rays.csv). The reference run used Python 3.12.14, NumPy 2.3.5 and SciPy 1.17.0. Each row includes the signal and grid, $R$, $\delta s$, shell angle, elapsed proper time, angular gain, $24\Delta\chi/\ell^3$, $A^2$, relative deviation from $A^2$, launch value of $W$ and maximum sampled depth $a-r$ at matched advanced time.

* Follow the two shell solver settings in the channel control through $s=3.51$, with Hermite interpolation for the delayed history and dense DOP853 output for the shell during the ray flight. At queried states the code checks the reconstructed mass against the integrated mass to $10^{-8}$ absolute and the shell density against its energy equation to $10^{-11}$ absolute.
* Both shots use Brent root finding with absolute tolerance $10^{-15}$. In $x$ the coarse and fine DOP853 step caps are $1/8$ and $1/16$. Relative and absolute tolerances change from $3\times10^{-11},2\times10^{-14}$ to $3\times10^{-13},2\times10^{-16}$. On the reference run $|X(1)|<4\times10^{-16}$, $|r(1)-a_f|<3\times10^{-15}$ and launch values of $W$ agreed within $5\times10^{-14}$. Both shots had $0<r<a$ and $f>0$ at 99 equally spaced interior probes.
* The two inverse-radius gain integrals agreed within $5\times10^{-9}$ relative. The physical-radius calculation agreed within $6.5\times10^{-4}$ relative. It is sensitive to cancellation at the shortest spacings. The stable gain changed by at most $7.1\times10^{-9}$ relative when refining both solvers together and by $4.1\times10^{-5}$ relative when changing the input grid from 8192 to 16384.

These are floating-point convergence checks on shared shell backgrounds. They establish neither a globally fastest path nor a source model for the incident records. All rays propagate locally on the bulk light cone. The gain compares that cone with travel confined to the evolving shell.
