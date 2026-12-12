# A smooth stress confined to a small patch

An imposed directional stress can have compact support and satisfy the transverse, trace-free (TT) constraints exactly. In the example below a patch of angular radius 0.001 radians places only **1.44 parts in ten million** of its squared spatial norm in orders 1000 through 1048. The amplitudes at orders 2 and 256 are even smaller. A test restricted to those 51 orders can therefore miss almost the entire source.

The [launch calculation](../HDBLAST_TENSOR_BAND_20261212/causality.md) gives 0.00146 radians as a conservative **upper limit** on angular reach under its geometric assumptions. We use that number as an outer envelope and 0.001 as a smaller example. Being inside the envelope does not establish that every point can be reached in time. No mechanism is given here to generate the stress, turn it on with a common time profile or align it with a copy on the opposite donor. The examples are prescribed fields in [material coordinates](../HDBLAST_TENSOR_ECHO_20261212/source.md).

## Building the field

Write the unit three-sphere metric as $d\chi^2+s^2\gamma_{AB}dx^A dx^B$, with $s=\sin\chi$ and $\gamma$ the unit two-sphere metric. A prime denotes a derivative in $\chi$. Let $D$ and $*$ be the two-sphere connection and Hodge star. Take any real degree-two scalar harmonic $Y$ of unit integral squared, so $D^2Y=-6Y$. Define

$$
X=*dY/\sqrt{6},\qquad Q_{AB}=\tfrac12(D_AX_B+D_BX_A).
$$

Here degree two is the angular label **on the two-sphere about the patch center**. The three-sphere order $\ell$ will vary. Commuting derivatives with the unit two-sphere Ricci tensor gives $D^A X_A=0$, $D^2 X_B=-5X_B$, $D^A Q_{AB}=-2X_B$ and $D^2 Q_{AB}=-2Q_{AB}$. Integration by parts gives $\int|X|^2=1$ and $\int|Q|^2=2$.

Choose a smooth radial function $f=s^2v$, with $v$ smooth and even near the origin and zero for $\chi\ge a$. Set the symmetric covariant components to

$$
T_{\chi\chi}=0,\qquad T_{\chi A}=f X_A,\qquad
T_{AB}=g Q_{AB},\qquad g=\tfrac12(s^2 f)'.
$$

The trace and radial divergence vanish by the two-sphere identities. The remaining divergence is $(f'+2\cot\chi\,f-2g/s^2)X_A=0$. Only local derivatives enter, so the field vanishes outside the patch.

**Regularity at the center.** In geodesic normal coordinates $x=\chi n$ one can write $X=P(n)\cdot dn$ with $P(x)=x\times A x$ for a constant symmetric trace-free matrix $A$ including the normalization of $Y$. This follows by writing $Y$ as a quadratic form on the unit sphere. The Cartesian tensor $U_{ij}=\partial_{(i}P_{j)}$ has polar components $0,\chi^2X_A/2,\chi^3Q_{AB}$. Consequently

$$
T=(g/\chi^3)U+
\left(f-\frac{g}{2\chi}\right)(d\chi\otimes X+X\otimes d\chi).
$$

The first coefficient is smooth and even. In the second term $d\chi=x\cdot dx/\chi$ and $X=P(x)\cdot dx/\chi^3$. The coefficient in parentheses is $\chi^4$ times a smooth even function. This removes the apparent singularity.

## Expansion by three-sphere order

Set $\lambda_\ell=\ell(\ell+2)$. The rough Laplacian $\nabla^i\nabla_i$ sends $T(f)$ to $T(h)$, where

$$
h=f''+2\cot\chi\,f'+(2-6/s^2)f.
$$

For a direct check, the extra Christoffel symbols in polar coordinates are $\Gamma^\chi_{AB}=-ss'\gamma_{AB}$ and $\Gamma^A_{\chi B}=(s'/s)\delta^A_B$. The radial pair gives zero, the mixed component gives $hX_A$ and the angular pair gives

$$
[g''-2\cot\chi\,g'+(2-2/s^2)g+4\cot\chi\,f]Q_{AB}
=\tfrac12(s^2h)'Q_{AB}.
$$

The regular profiles with eigenvalue $2-\lambda_\ell$ are

$$
u_\ell=s^2 C_{\ell-2}^{3}(\cos\chi),\qquad \ell\ge2,
$$

with $C$ the Gegenbauer polynomial. To verify the normalization, let $z=\cos\chi$, $q=1-z^2$ and $U_\ell(z)=\sin[(\ell+1)\chi]/\sin\chi$. This polynomial satisfies $q U_\ell''-3zU_\ell'+\lambda_\ell U_\ell=0$, with derivatives here taken in $z$. Differentiating twice gives the equation for $C=U_\ell''/8$,

$$
q C''-7z C'+(\lambda_\ell-8)C=0,\qquad
C(1)=\frac{(\ell-1)\ell(\ell+1)(\ell+2)(\ell+3)}{120}.
$$

Substitution gives $h(u_\ell)=(2-\lambda_\ell)u_\ell$. Integrating by parts first with the once-differentiated equation and then with the original gives

$$
N_\ell=\int_0^\pi s^2 u_\ell^2\,d\chi
=\frac1{64}\int_{-1}^1 q^{5/2}(U_\ell'')^2\,dz
=\frac{(\lambda_\ell-3)\lambda_\ell}{64}\int_{-1}^1 q^{1/2}U_\ell^2\,dz
=\frac{\pi(\ell-1)\ell(\ell+2)(\ell+3)}{128}.
$$

The full squared norm, integrating over the unit three-sphere, is

$$
\begin{aligned}
\|T(f)\|^2
&=\int_0^\pi\left[2f^2+\frac{((s^2f)')^2}{2s^2}\right]d\chi\\
&=\int_0^\pi\left[3f^2+\tfrac12s^2(f')^2\right]d\chi
=\int_0^\pi s^6\left[4v^2+\tfrac12(v')^2\right]d\chi.
\end{aligned}
$$

The second and third forms follow by integration by parts. Polarizing the second gives $\langle T(f),T(u_\ell)\rangle=\tfrac12\lambda_\ell\int s^2 f u_\ell\,d\chi$. The modes exhaust this family. In the last form of the norm, $v$ is a smooth function of $z$ and can be approximated with its first derivative by polynomials, for instance by approximating the derivative uniformly and integrating. The polynomials $C_{\ell-2}^3$ span those polynomials, one at each degree.

Thus the full squared projection at order $\ell$ for the unnormalized source is

$$
c_\ell^2=\frac{\lambda_\ell}{2N_\ell}
\left(\int_0^a s^2 f u_\ell\,d\chi\right)^2
=W_\ell\left(\int_0^a s^6 v P_\ell\,d\chi\right)^2,
\quad P_\ell=\frac{C_{\ell-2}^3(\cos\chi)}{C_{\ell-2}^3(1)},
\quad W_\ell=\frac{(\ell-1)\ell^2(\ell+1)^2(\ell+2)^2(\ell+3)}{225\pi}.
$$

There is no multiplicity factor. Only one basis direction per order is used by this field. Parseval gives $\sum_{\ell\ge2}c_\ell^2=\|T(f)\|^2$.

## Bounds that hold across profiles

For $2\le\ell\le1048$ and $0\le\chi\le a\le0.00146$,

$$
0<L_\ell=1-\frac{(\ell-2)(\ell+4)a^2}{14}\le P_\ell\le1.
$$

Indeed the polynomial equation gives a terminating series in $t=\sin^2(\chi/2)$ starting at 1, with successive terms in ratio $-(\ell-2-k)(\ell+4+k)t/[(k+1)(k+7/2)]$ starting at $k=0$. Absolute ratios decrease from a value at most $(\ell-2)(\ell+4)a^2/14<1$. Keeping the first two terms bounds the sum below.

Let $F^2=\sum_{\ell=1000}^{1048}c_\ell^2$ and $B^2=c_2^2+c_{256}^2$ as in the [timing test](../HDBLAST_TENSOR_BAND_20261212/). If $v\ge0$ and nonzero, the common factor $(\int s^6 v)^2$ cancels from the bounds, so

$$
\frac{B}{F}\le\sqrt{\frac{W_2+W_{256}}{\sum_{\ell=1000}^{1048}W_\ell L_\ell^2}}<0.000671.
$$

A separate bound on $F^2$ allows $v$ to change sign. Set $G_\ell(\chi)=\int_0^\chi\sin^6 u\,P_\ell(u)\,du$. Then $|G_\ell|\le\chi^7/7$. Integrate $\int s^6 v P_\ell=-\int G_\ell v'$ and use Cauchy–Schwarz with $\int s^6(v')^2\le2\|T\|^2$ and $s\ge\chi(1-a^2/6)$. This gives

$$
\frac{F^2}{\|T\|^2}\le
\frac{2a^9}{441(1-a^2/6)^6}\sum_{\ell=1000}^{1048}W_\ell<0.000012 .
$$

These bounds concern this axial degree-two family. Neither bound estimates a receiver amplitude. The small $B/F$ applies to the [earlier sign criterion](../HDBLAST_TENSOR_BAND_20261212/) only when retaining the specified 51 orders and their common time profile. Other orders have their own transfer functions.

## An explicit bump

Use $v=\exp[1-1/(1-(\chi/a)^2)]$ for $\chi<a$ and zero otherwise. All derivatives vanish at the patch edge. [The code](weights.py) evaluates the radial integrals with Gauss–Legendre quadrature. To avoid cancellation for small $\chi$, the recurrence uses $P_2=1$, $d_2=0$ and

$$
d_{\ell+1}=\frac{(\ell-2)d_\ell-4(\ell+1)\sin^2(\chi/2)P_\ell}{\ell+4},
\qquad P_{\ell+1}=P_\ell+d_{\ell+1}.
$$

| Radius in radians | Full squared norm | $B/F$ | Fine fraction $F^2/\|T\|^2$ | Fraction above 1048 | Largest coefficient squared through 65536 occurs at |
|---:|---:|---:|---:|---:|---:|
| 0.001 | $1.05954\times10^{-16}$ | 0.000583420 | $1.43904\times10^{-7}$ | 0.999999584 | 6390 |
| 0.00146 | $7.02878\times10^{-16}$ | 0.000607487 | $3.97933\times10^{-6}$ | 0.999988346 | 4376 |

The amplitude convention for $v$ sets the raw norm. Rescaling the stress changes neither the ratio nor the fractions. The code returns squared coefficients divided by the **full** squared norm. It subtracts the cumulative fraction from one to estimate the omitted fraction. [Both 96- and 192-node calculations](weights.json) agree at the precision displayed. The numerical integrals have no certified error enclosure. The two inequalities above use rational comparisons in the code, separately from the quadrature.

~~~sh
python -I -B weights.py --output /tmp/weights.json
~~~
