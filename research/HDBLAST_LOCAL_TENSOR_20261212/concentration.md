# How much can any compact tensor put in the echo band?

On the unit three-sphere, let $P$ keep **all** transverse, trace-free tensor harmonics with $1000\le\ell\le1048$. Let $\Lambda(a)$ be the supremum of $\|PT\|_2^2/\|T\|_2^2$ over nonzero, globally weak transverse and trace-free (TT) fields supported inside a closed cap of radius $a$. The squared norm integrates the squared Frobenius norm over solid angle. The [separation proof](parity.md) makes this the same supremum for smooth TT fields supported inside the cap, by density. For the two example radii the [exact rational comparisons](certificate.py) give these outward enclosures.

| Radius | Lower bound | Upper bound | Upper bound for even sectors | Upper bound for odd $j\ge3$ |
|---:|---:|---:|---:|---:|
| 0.001 | 0.00000034980177 | 0.00000034980182 | 0.00000002670172 | 0.00000000409981 |
| 0.00146 | 0.00000945118018 | 0.00000945118408 | 0.00000171561770 | 0.00000026341722 |

The bounds apply to the specified cap sizes independently of any simulation. Using the larger one for a single seed is conditional on [how far a disturbance can travel](../HDBLAST_TENSOR_BAND_20261212/causality.md). Support at onset does not constrain the entire history unless the pattern stays put. A general stress confined to a cap may have a TT part extending outside it. In that case see [the weaker, different bound](bound.md).

## Reduction

The fraction of a sum of orthogonal sectors is a weighted average of their fractions. Start with an odd sector of two-sphere degree $j\ge2$. Write $J=j(j+1)$, $n=\ell+1$, $x=\chi/a$, $v(x)=u(ax)$ for its potential in [parity.md](parity.md). Let $\mathrm{sinc}(y)=\sin(y)/y$ with value 1 at zero. The normalized radial modes evaluated at $\chi=ax$ are $A_{nj}a^{j+1}h_n(x)$, with

$$
h_n=x^{j+1}\mathrm{sinc}^{j+1}(ax)
 \frac{C_{n-j-1}^{j+1}(\cos ax)}{C_{n-j-1}^{j+1}(1)},\qquad
A_{nj}^2=\frac{2 n^2\prod_{k=1}^j(n^2-k^2)}{\pi[(2j+1)!!]^2}.
$$

Here $A_{nj}$ follows by inserting $C_m^\alpha(1)=(2\alpha)_m/m!$ in the normalization. The desired quotient is

$$
\frac{\sum_n b_n |\langle h_n,v\rangle|^2}{Q(v)},\quad
 b_n=(n^2-1)A_{nj}^2 a^{2j+5},\quad
 Q(v)=\int_0^1\left[|v'|^2+\left(\frac{Ja^2}{\sin^2(ax)}-a^2\right)|v|^2\right]dx .
$$

Sum over $1001\le n\le1049$ with $n>j$. The scalar product uses $dx$ and $v\in H^1_0(0,1)$. Two powers of $a$ come from squaring the measure in the numerator, one more from the derivative in the denominator. The even fraction for the same potential is bounded by the odd fraction times $(1049a)^2/(\pi^2+J)$ by [the parity inequality](parity.md).

## Discarding all but one sector

Replace the potential in $Q$ by $J/x^2$ to get $Q_0\le Q$. Indeed $\csc^2 y\ge y^{-2}+1/3$ for $0<y<\pi$ by pairing the positive and negative poles in the differentiated partial fraction expansion of cotangent. The Dirichlet Green operator $G$ for $Q_0$ preserves positivity (test the weak equation against the negative part). For $m\ge j+1$,

$$
Gx^m=\frac{x^{j+1}-x^{m+2}}{(m+2)(m+1)-J}.
$$

The endpoint bound on the Gegenbauer ratio gives $|h_n|\le x^{j+1}$. For instance the ratio at $\cos\theta$ is the weighted average of $(\cos\theta+i t\sin\theta)^{n-j-1}$ on $-1<t<1$ with weight $(1-t^2)^j$, by the Gegenbauer integral formula. For any $q\ge |h_n|$, Cauchy–Schwarz in the $Q_0$ inner product gives

$$
|\langle h_n,v\rangle|^2 \le Q_0(v)\langle h_n,Gh_n\rangle\le Q(v)\langle q,Gq\rangle.
$$

Take $q=x^{j+1}$. The resulting odd upper bound is $\sum b_n/[(2j+3)^2(2j+5)]$. The ratio of the next degree's bound to this one, when the denominator is nonzero, is at most $(1049a)^2/[(2j+5)(2j+7)]<1$. Thus the $j=3$ value covers every higher odd degree. The $j=2$ value with the even factor covers all even degrees.

## Tight bounds on the odd quadrupole

For $j=2$ expand the Gegenbauer ratio in $\sin^2(ax/2)$. With $D_0=1$,

$$
h_n=x^3\sum_{k=0}^{n-3} (-1)^k D_k x^{2k}
\mathrm{sinc}^3(ax)\mathrm{sinc}^{2k}(ax/2),\qquad
\frac{D_{k+1}}{D_k}=\frac{[n^2-(k+3)^2]a^2}{2(k+1)(7+2k)}.
$$

The terms decrease in magnitude since $(1049a)^2/14<1$. Keeping terms through $k=6$ bounds the sum above and through $k=7$ below. In each term bound the product of sinc factors between $1-r_k x^2$ and $1-r_k x^2+r_k^2 x^4/2$, where $r_k=a^2(1/2+k/12)$. For each factor let $d_i=y_i^2/6$ for its argument $y_i$. Taylor bounds give $d_i-d_i^2/2\le1-\mathrm{sinc}(y_i)\le d_i$. The first two inclusion-exclusion inequalities for the product give the stated bounds since $\sum_i d_i=r_k x^2$. Reverse the substitutions for terms with negative sign. This gives rational polynomials $0\le h_n^-\le h_n\le h_n^+$. The code checks positivity after factoring out $x^3$ by subtracting the magnitudes of all negative coefficients from the constant.

For an upper bound sum the individual estimates with $q=h_n^+$. For a lower bound choose a single trial function $v=Gp$ with $p=\pi\sum b_n h_n^-$. This nonnegative trial function is admissible. Here $Q\le Q_0+2a^2\|\cdot\|^2$ since $\sin y\ge y(1-y^2/6)$ and $6[(1-y^2/6)^{-2}-1]\le3y^2$ over this range. Hence

$$
\frac{\sum b_n\langle v,h_n^-\rangle^2}
{\langle v,p\rangle+2a^2\langle v,v\rangle}
\le\Lambda(a)\le
\sum b_n\langle h_n^+,G h_n^+\rangle ,
$$

where the last inequality for the full space uses the checks that the other sector bounds fall below this trial value. The upper estimate adds individual maxima, so it need not equal the joint maximum. The lower estimate uses one common profile.

[certificate.py](certificate.py) integrates monomials exactly, bounds $\pi$ by alternating series in Machin's formula, and rounds out to 14 decimal places. [certificate.json](certificate.json) contains the results. An [independent finite-element discretization](fem.md) resolves an optimum inside this interval. Neither calculation estimates tensor energy, detector sensitivity or a probability.
