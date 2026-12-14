# A first correction for sampling after the wave arrives

A receiver samples over time. Even a point source with the prescribed onset need not give a constant polarization ratio behind the first wave. Here we compute the **derivative at onset** without evaluating the unknown first correction to the scalar Green function. We assume the [smooth isolated transverse branch](../HDBLAST_FIRST_SIGNAL_20261214/signal.md), its differentiated local retarded expansion and the exact source calibration. A fixed angular cutoff changes the onset completely. This section concerns the untruncated point problem.

## Use the same retarded clock at both receivers

Let $t$ denote reception proper time, $\chi$ the fixed angular distance and $u(t,\chi)$ the proper source time of the latest emission whose first ray reaches $(t,\chi)$. Set $u=0$ at source onset. Let $a_*=a(0)$ and $H_*=\dot a(0)/a_*$. Write $D=\partial_\chi|_t$, $c=\cot\chi$, and $p=Du=-a(u)b$, where $b$ is the tangential fraction at launch. The last identity follows by inverting the [endpoint formula](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md). A small proper delay $\delta$ after arrival at the receiver gives $u=g\delta+O(\delta^2)$ with the frequency ratio $g$ of that ray. Equal raw delays need not give equal $u$.

Use $g_j(v)=v_+^j/\Gamma(j+1)$, with negative powers defined by distributional differentiation. Along the ray the causal scalar kernel per proper source event has the local form

$$
 \mathcal A_0\,g_{-3/2}(u-\tau)+\mathcal B_0\,g_{-1/2}(u-\tau)+\cdots .
$$

The amplitudes depend on $(t,\chi)$, with any linear variation in $\tau-u$ absorbed in $\mathcal B_0$. The leading $\mathcal A_0$ is proportional to the inverse square root of physical screen volume. All overall constants below are common to both components. For the [two scalar fields](angular.md) the source measure contributes $a(\tau)^3$ because the angular delta is normalized on the unit sphere. Convolution with $g_m(\tau)a(\tau)^{3-m}$ gives

$$
 F_m=a_*^{3-m}\mathcal A_0\left[
 g_{m-1/2}(u)+
 \left(\mathcal B_0/\mathcal A_0+(3-m)(m+1)H_*\right)g_{m+1/2}(u)+\cdots\right].
$$

This uses $\tau g_m=(m+1)g_{m+1}$ and $g_i*g_j=g_{i+j+1}$. A cutoff equal to one near zero leaves these coefficients unchanged.

The leading two differential orders in the plus and negative cross operators are $D^k+c_k cD^{k-1}$ with $(m,k,c_k)=(7,4,2)$ and $(6,3,1)$. After extracting the leading amplitude multiplying $g_{5/2}$, the next coefficient multiplying $g_{7/2}$ is

$$
 \frac{\mathcal B_0}{\mathcal A_0}+(3-m)(m+1)H_*+
 k\frac{D\log\mathcal A_0}{p}+
 \frac{k(k-1)}2\frac{Dp}{p^2}+\frac{c_k c}{p}.
$$

Divide the components. The unknown term $\mathcal B_0/\mathcal A_0$ cancels, the expansion term gives $-32+21=-11$ and $g_{7/2}/g_{5/2}=2u/7$. Therefore

$$
 r=\frac{H_+}{H_\times}
 =-\frac{p}{a_*}\left[1+\frac{2u}7
 \left(\frac{D\log\mathcal A_0+c}{p}
       +3\frac{Dp}{p^2}-11H_*\right)+O(u^2)\right].
$$

The prefactor still varies with $u$. Use $\mathcal A_0\propto b^{3/2}/[a_f^{3/2}\sin\chi\sqrt T]$ from the screen calculation. Here $T$ is the meridional Jacobi field at landing and $a_f$ is the reception radius. Since $D/p=\partial_u|_t$, the $\cot\chi$ terms cancel. With all derivatives on the right evaluated at onset,

$$
 \boxed{r=b(0,\chi)[1+K_\chi u+O(u^2)],\qquad
 7 K_\chi=7\partial_u\log b|_\chi+
 9\partial_u\log b|_t-9H_*-\partial_u\log T|_t.}
$$

**Flat check.** In the plane slab replace $\chi$ with tangential distance $B$ and $c$ with $1/B$. The distance is $R=\sqrt{B^2+d^2}$, $p=-B/R=-b$ and $\mathcal A_0\propto R^{-3/2}$. Substitution in the formula before the box yields $(9-8/b^2)/(7R)$ as the relative slope in proper time, exactly the [independent slab result](../HDBLAST_FIRST_SIGNAL_20261214/finite.md).

## Computing and bounding the derivatives

Write $e,f$ for the conformal emission and reception clocks, and $\lambda=\log h_e$ for the initial angular speed parameter in [the ray system](../HDBLAST_FIRST_SIGNAL_20261214/geometry.md). Reset $e=0$ after differentiating. Along the ray use angle $\theta$ as parameter, $0\le\theta\le\chi$. Define

$$
 k=6M(1/a+BY)^2-1,\quad k_y=12MB(1/a+BY).
$$

Let $C,T$ solve $w''=kw$ in $\theta$ with initial data $(1,0)$ and $(0,1)$ respectively. Primes below denote angle derivatives. Write $\mu_e=\tanh\lambda$ and $\mu_f=-\tanh\log h_f$. For a shift of emission clock at fixed landing clock let $V=(\partial_e Y)/h$ and $Z=\partial_e\log h$, taking variations at fixed coordinate $x$ before changing to angle. Linearization gives

$$
 V'=Z,\qquad Z'=kV,\qquad
 V=-\sinh\lambda\left(C-\frac{C_f}{T_f}T\right).
$$

In fact $V(0)=-Y'_x(e)/h_e=-\sinh\lambda$ and $V(\chi)=0$. With $A_e=G_y(e,0)/2$, the two dimensionless derivatives are

$$
 L=\partial_e\log b|_f=\mu_e A_e-\mu_e\sinh\lambda\,C_f/T_f,\qquad
 L_*=\partial_e\log b|_\chi=L-\frac{\mu_e\mu_f}{b T_f}.
$$

The first follows from $\partial_e\lambda=Z(0)-A_e$. The second uses $Y_\lambda=hT$, $\partial_f\lambda|_e=\mu_f/(b_f T_f)$ and $df/de|_\chi=b_f/b$.

For $P=\partial_e T$ and $Q=\partial_e T'$ at fixed $x$, vary the first-order equations $T_x=h T'$ and $(T')_x=h kT$ to get

$$
 P'=Q+ZT',\quad Q'=kP+(kZ+k_y hV)T,\quad (P,Q)(0)=(-h_e,0).
$$

Put $q=-P_f/T_f$. Thus $7a_* K_\chi=7 L_*+9L+q-9a_* H_*$. The [code](slopes.py) integrates the equivalent variations of $(Y,\log h,\theta,T,T')$ with respect to start and launch independently. It eliminates the launch change by imposing $Y_f=0$. Nearby shots with shifted starts, holding either reception clock or angle fixed, give a centered difference check of all three derivatives. The code uses two spacings and fourth-order extrapolation.

### Sign of the paired change

Under the previous window bounds $0<\chi\le5/47$, $1.6<k<1.8$, $0<k_y h<27$, $1\le h_e<1.005$, and both $\sinh\lambda$ and $\mu_f/b_f$ are below $.035\chi$. The last bounds follow by integrating $0<G_y/2<.034$ over a conformal length shorter than $\chi$, during which $h$ crosses one. Hence $|L|,|L_*|<.0005$. Comparison with constant $k=1.8$ gives $\chi\le T_f\le1.004\chi$ and $C_f,T'_f\le1.011$. In the forward solution matrix from $\theta$ to $\chi$, $1\le U_{11}\le1.011$ and $0\le U_{12}\le1.004(\chi-\theta)$.

The function $V$ is nonpositive and increasing by its two endpoint conditions and $k>0$. Thus $Z\ge0$, $\int Z\,d\theta=\sinh\lambda$ and $|V|\le.035\chi$. Variation of constants gives

$$
 q=h_e C_f/T_f-\frac{1}{T_f}\int_0^\chi
 [U_{11}ZT'+U_{12}(kZ+k_yhV)T]\,d\theta .
$$

The nonnegative part of the integral divided by $T_f$ is at most $.035[1.011^2+1.004^2(1.8)\chi^2]<.038$. The magnitude of the negative part divided by $T_f$ is at most $1.004^2(27)(.035)\chi^3/6<.0003$. Consequently

$$
 \frac{1}{1.004\chi}-.038\le q\le\frac{1.005(1.011)}{\chi}+.0003 .
$$

Use the two fixed angles, $4.56<a_*<4.65$ and the same source event. The $H_*$ term cancels in the difference and the two $L$ terms contribute at most $.016$ in the numerator. This proves

$$
 1.14<K_{\rm near}-K_{\rm far}<1.21,\qquad
 D'(0)=10^6\frac{b_{\rm far}}{b_{\rm near}}(K_{\rm near}-K_{\rm far})>0 ,
$$

where $D(u)=10^6[1-r_{\rm far}(u)/r_{\rm near}(u)]$ compares **matched proper emission lags**. The unit for each slope is the inverse AdS time unit. The symbol $D$ in this last formula denotes the paired deficit, distinct from the angular derivative above.

## A way to remove first-order drift

Two aligned samples give $2D(u)-D(2u)=D(0)+O(u^2)$. If each measured deficit has additive error bounded by $\epsilon$, this extrapolation can amplify the error up to $3\epsilon$. The result presupposes synchronization and two samples inside the relevant direct branch. Higher-order terms, finite source size and receiver response need separate bounds. In particular these expansions have **no established uniform error at a specified finite delay** as incidence approaches grazing. The numerical [slope table](slopes.csv) evaluates the derivative, not the unknown remainder.
