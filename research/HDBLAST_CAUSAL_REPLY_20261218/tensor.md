# A finite gain bound for tensor waves

[Overview](README.md) · [Tensor equations and conventions](../HDBLAST_TENSOR_ECHO_20261212/equations.md) · [Launch geometry](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) · [Exact checks](tensor.py)

For the expanding example with emitter radius $e=1.8$, the positive wave energy defined below grows by **at most a factor of 20** from first reception through receiver radius 6, in the absence of additional tensor forcing. The bound holds for every angular order $\ell\ge2$. It allows reflection and curvature scattering throughout the domain. It requires no estimate of the earliest return time.

The receiver absorbs the spherical matter flux. Its tensor boundary condition reflects waves in the mirror-symmetric sector. The energy here is a quadratic norm of a linear perturbation on outgoing null cuts. It does not give the gravitational energy transferred to matter at second order.

We assume a solution with compatible data on a complete initial cut and sufficient regularity to take the interface traces and integrate the currents below. For piecewise smooth coefficients the estimates apply on each smooth interval and join by continuity. We do not prove existence for rough initial data.

## A single tensor harmonic

Use a real transverse, trace-free tensor harmonic $\mathbb T_{ij}$ on the unit three-sphere with unit integrated squared norm and negative Laplacian eigenvalue $\lambda-2$, where $\lambda=\ell(\ell+2)$. Write $\delta g_{ij}=2r^2 h\,\mathbb T_{ij}$. This gauge-invariant tensor amplitude is independent of scalar-type displacement of either layer. The radial dust has zero tensor stress and the angular area has zero first variation in this sector.

In the gap take the radial metric $-f\,du^2-2\,du\,dr$ with $f=1+r^2-\mu(u)/r^2>0$ and $\mathcal P=-\mu'\ge0$. Use the same form in the regular core with $u_i$ in place of $u$ and $\mu=0$. The [Kodama–Ishibashi tensor equation](../HDBLAST_TENSOR_ECHO_20261212/equations.md) in either region is

$$
 \partial_u(r^3 h_r)+\partial_r[r^3(h_u-fh_r)]+\lambda r h=0 .
$$

Use $h=O(r^\ell)$ at the regular center. Let $U$ denote the unit surface tangent and $n$ the normal toward increasing radius on each side of the emitter. At $r=e$ put

$$
 A=\sqrt{1+e^2},\qquad D=\sqrt{f(u,e)},\qquad
 \alpha=\frac{du_i}{du}=\frac DA .
$$

On the gap side $U=D^{-1}\partial_u$ and $n=-D^{-1}\partial_u+D\partial_r$. Use $A,u_i$ on the core side. Induced metric continuity and the mixed-index Israel jump give

$$
 [h]=0,\qquad [nh]=-6\Pi ,
$$

where the jump is gap minus core and $\delta S^i{}_j=\Pi\mathbb T^i{}_j$ is optional emitter stress. The variation of the inverse metric cancels the background curvature term in $\delta K^i{}_j$, leaving $(nh)\mathbb T^i{}_j$. An isotropic emitter has $\Pi=0$.

At the receiver $r=a(u)$ let $v=da/d\tau$, $\beta=\sqrt{f(u,a)+v^2}$ and $L=\beta+v$. Then $du/d\tau=1/L$, $a'=vL$ and on the chosen interior

$$
 U=L^{-1}\partial_u+v\partial_r,\qquad
 n=-L^{-1}\partial_u+\beta\partial_r .
$$

Mirror symmetry doubles the normal derivative jump. With zero receiver tensor stress this gives $nh=0$. Writing dots for derivatives along the corresponding surface gives $h_r=\dot h_w/L$ and $h_u=\beta\dot h_w$ there.

## Where the signs enter

Multiplication by $h_u$ gives

$$
 E=\tfrac12(r^3 f h_r^2+\lambda r h^2),\qquad
 F=r^3 h_u(h_u-fh_r),\qquad
 \partial_u E+\partial_r F=\tfrac12 r^3 f_u h_r^2.
$$

Let $I=\int_0^e E_i(u_i(u),r)\,dr$. The core flux vanishes at the center. At the emitter $F_g=-D^2e^3\dot h_e\,n h_g$ and $F_i=-A^2e^3\dot h_e\,n h_i$. The change of clock and the core weight each supply one factor of $\alpha$. Hence

$$
 \left(\alpha I+\int_e^a E\,dr\right)'
 =\alpha'I+\frac{\mathcal P}{2}\int_e^a r h_r^2\,dr
 +6D^2e^3\Pi\dot h_e
 +\frac{a^3 a'}2\left(\frac{\lambda h_w^2}{a^2}-\dot h_w^2\right).
$$

Both emission terms preceding the applied stress are nonnegative. The moving wall term $a'E-F$ has competing signs. A decrease of this energy does not follow from expansion or absence of anisotropic stress.

## A multiplier that follows the wall

On a smooth expanding interval with $a>e$ and $a'>0$, put

$$
 C=\frac{a'}{a-e},\qquad X=\frac er,\qquad Z=XC(r-e).
$$

Multiply the wave equation by $Xh_u+Zh_r$ and define

$$
 E_r^*=\tfrac12 r^3(Xf+2Z)h_r^2,\qquad E_\Omega^*=\tfrac12 X\lambda r h^2,
 \qquad E^*=E_r^*+E_\Omega^*,\qquad
 F^*=XF+\tfrac Z2(\lambda r h^2-r^3 f h_r^2).
$$

At $e$ the flux is unchanged. At $a$ the equality $Z=Xa'$ gives $F^*=a'E^*$ exactly. Define

$$
 \rho=1-e/r,\qquad \omega=\frac{2C(r-e)}{f+2C(r-e)},\qquad
 G=(1-\omega)G_1+\omega G_2 ,
$$
$$
 G_1=\frac{f_u}{Cf}-1+\rho+\frac{f}{2Cr},\qquad
 G_2=\frac{C'}{C^2}+\frac{f_r}{2C}+\frac94\rho .
$$

The product rule and completion of the square give

$$
 \partial_u E^*+\partial_r F^*
 =C(E_\Omega^*+G E_r^*)
 -Xr^2\left[h_u-\tfrac12(f-3C(r-e))h_r\right]^2 .
$$

Consequently $\mathcal E=\alpha I+\int_e^a E^*dr$ obeys

$$
 \mathcal E'\le C\,g\,\mathcal E+6D^2e^3\Pi\dot h_e,\qquad
 g=\max\left(1,\frac{\alpha'}{C\alpha},\sup_{e\le r\le a}G\right).
$$

On compact intervals of this class the weights are bounded above and below relative to the original energy. The resulting exponential bound is independent of $\ell$. Zero tensor data on a complete initial cut remain zero for an isotropic emitter. The same estimate sums over orthogonal harmonics.

## An explicit bound through radius 6

Use the [stationary source](../HDBLAST_STATIC_EMITTER_20261218/optimum.md) at $e=1.8$ with initial mass 8 and the common launch slice. First reception occurs at $a_*>2.46$. Throughout the active interval $0\le\mathcal P<13$. For the receiver write

$$
 B=9/8,\quad Y=a^4R,\quad \sigma=B+R,\quad H=v/a,\quad
 x=\sigma+H,\quad W=x-B,\quad a'=a^2 Hx .
$$

Use the [uniform bounds](../HDBLAST_EMITTER_LAUNCH_20261218/radii.md) $H>.463$, $x>1.588$ and $\mu+2BY>4.88$. Also

$$
 a\,\frac{dx}{da}=\frac{2(17/64-W^2)-a^{-2}}{H}
 =\frac{a^{-2}-4xR-2\mu a^{-4}}{H}.
$$

The initial free value $W(a_*)<.565$ is bounded above by the free value at 2.46. The derivative at $.565$ is negative. Thus $.735<Hx<.955$, giving $5.29<C<9$ from the extrema of $a^2/(a-e)$.

Put $t=1-e/a$ and $S=1/(Hx)+1/H^2$. Since $dY/da\ge0$ and $x/H^2\ge BS$,

$$
 a\,\frac{d\log(Hx)}{da}
 \le S(a^{-2}-4xR-2\mu a^{-4})+4R/H
 \le S(a^{-2}-9.76a^{-4})<.16 .
$$

The last bound uses $S\le1/.735+1/.463^2$. Hence $C'/C^2\le2.16t-1$. The remaining estimates follow directly from $e\le r\le a$,

$$
 \frac{f_u}{Cf}\le\frac{13}{5.29(e^2+e^4-8)}<.43,\qquad
 \frac f{Cr}\le\frac{(1+a^{-2})t}{.735}<1,\qquad
 \frac{f_r}{2C}\le\frac{\max(e+8/e^3,a+8/a^3)t}{.735a}<1.76t .
$$

The middle upper bound increases up to $a=6$. Also $f\ge7.2(r-e)$ since $r^2[(r-3.6)^2+1]\ge8$. For the latter inequality split at $2.6$ and $3$ and use that $r(3.6-r)$ decreases on $[e,3]$. Thus $\omega\le5/7$, $G_1\le t-.07$, $G_2\le6.17t-1$ and $\alpha'/(C\alpha)<.215$. Consequently $G\le\max(t-.07,(32.85t-5.14)/7)$, since the mixture is affine in $\omega$. Comparing the second term to 1 up to $t=7/19$ and to $(19t-3)/4$ thereafter gives

$$
 g\le\max(1,(19t-3)/4).
$$

As $C\,du=da/(a-e)$, the two upper bounds exchange at $a_c=2.85$. Integration gives

$$
 \exp\!\int Cg\,du
 \le\frac{a_c-e}{2.46-e}
 \left(\frac6{a_c}\right)^{19/4}
 \left(\frac{a_c-e}{6-e}\right)^{3/4}<20 .
$$

## A bound on the receiver amplitude

For an applied tensor stress the same factor multiplies the budget

$$
 \mathcal B=\mathcal E_{\rm initial}+\int(6D^2e^3\Pi\dot h_e)_+\,du ,
$$

where the subscript denotes the positive part. This work depends on the solution. To convert the estimate to a bound at the receiver, complete a square in each region. The core gives

$$
 2I=\ell e^2h_e^2+\int_0^e\left[r^3(h_r-\ell h/r)^2+r^5 h_r^2\right]dr .
$$

In this example $f\ge1$ throughout the gap and $\alpha\le1$. Therefore

$$
 2\int_e^a E^*dr\ \ge\ \alpha e\int_e^a (r^2 h_r^2+\lambda h^2)\,dr
 =\alpha e\left[\ell(ah_w^2-eh_e^2)+\int_e^a\left(r^2(h_r-\ell h/r)^2+\ell h^2\right)dr\right].
$$

Adding the core with its weight $\alpha$ cancels the emitter endpoint. Thus $2\mathcal E\ge\alpha e a\ell h_w^2$. Since $\alpha>.64$, at $a=6$ we obtain

$$
 |h_w|^2\le\frac{40\mathcal B}{\alpha e a\ell}<\frac{5.8\mathcal B}{\ell}
 \quad\text{for }\mathcal B>0 .
$$

This controls an absolute amplitude from a specified wave budget. It gives no ratio of pointwise amplitudes and does not predict a tensor signal from spherical luminosity alone.

Run `python3 -I -B tensor.py` for rational checks of the numerical inequalities, the wall cancellation and sample values of the pointwise identities.
