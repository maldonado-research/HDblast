# When a majority of conversions gain energy but the mean can fall

[Interval calculation](basis.py) · [Timing model](../HDBLAST_TIMING_20261215/README.md)

**Knowing exactly how many products gain energy can leave the sign of the mean transfer undetermined.** For the same fixed Hamiltonian, two incoming states have the same conversion probability, the same free arrival law at the entrance and the same fraction of conversions above the parent energy. This fraction is between 57.9% and 58.1% in both states. The mean shift per conversion is positive for one state and negative for the other. The energy carried by the minority matters.

The calculation below also supplies a linear independence result for a proof involving additional thresholds. The quantitative bounds on the size of the shift apply to the explicit two-bin example here.

## An independence test at the parent energy

Use the [regulated source](../HDBLAST_WORK_20261215/clock.md) with parent energy $\Omega=1/2$, $P=v\Omega$, $v=\sqrt{0.9996}$ and $d=\Omega-P$. The pair has energy $P+dS$ with $S=\sigma/d$. The auxiliary coordinate has mass $md$ with $m=0.84$. Its spatial interaction is $\sin^2(\pi Q/L)$ on $[0,L]$ and zero elsewhere, $q=dL=8$. Keep the squared coupling $\eta(\sigma+dv)/(2\pi)$ for $0\le\sigma\le4d$ with $\eta=10^{-8}$.

For right-moving input at kinetic energy $K=d\,y$ write $y=r+hx$ with $r=0.42$, $h=0.415$ and $-1\le x\le1$. Let $\nu_x$ be the outgoing conversion probability measure in $S$, divided by $\eta$ and summed over both source directions. Define

$$
 n(x)=\int d\nu_x,\qquad T_1(x)=\int_{S>1}d\nu_x,\qquad
 t(x)=\int(S-1)\,d\nu_x .
$$

Use $F_o(x)=[F(x)-F(-x)]/2$ and $(F,G)=\int_{-1}^1(1-x^2)^2F(x)G(x)\,dx$. For $z=x^2$, take the column vector

$$
 p(x)=x\begin{pmatrix}
 (-3+9z)/2\\
 (15-110z+143z^2)/8\\
 (-35+455z-1365z^2+1105z^3)/16
 \end{pmatrix}.
$$

The entries are odd and orthogonal to $x$. The program checks this in rational arithmetic using $(1,x^{2j})=16/[(2j+1)(2j+3)(2j+5)]$. Put $m_F=((p_j,F))_{j=1}^3$ and $\mathcal M=[m_n,m_{T_1},m_t]$. For the **exact finite-coupling moments** the interval calculation yields

$$
 -3.2\times10^{-8}<\det\mathcal M<-1.9\times10^{-8}.
$$

Integrating a proposed relation among $x,n_o,(T_1)_o,t_o$ against $p$ kills the $x$ term and replaces the other three functions by their columns. The determinant then forces every coefficient to vanish. In particular $t_o$ lies outside the span of $x,n_o,(T_1)_o$.

## An explicit pair of preparations

Define these quantities from the exact functions, including repeated scattering,

$$
 U(x)=-\det[m_n,m_{T_1},p(x)],\qquad
 A=-\frac{(1,t)}{(x^2,t)},\qquad Z=\frac{16}{15}+\frac{16A}{105}.
$$

By linearity in the last column, $(U,x)=(U,n)=(U,T_1)=0$ and $(U,t)=-\det\mathcal M>0$. The incident probability densities in $dx$ are

$$
 \rho_\pm(x)=\frac{(1-x^2)^2}{Z}\,[1+Ax^2\pm3000 U(x)].
$$

The interval calculation verifies $28<A<29$ and $3000|U(x)|/(1+Ax^2)<0.9$ on 512 cells of $[0,1]$ and hence by reflection on the band. Both densities are positive in the interior. They integrate to one, have mean $y=r$ and agree in all even central moments. The real energy amplitudes $\sqrt{\rho_\pm((y-r)/h)/h}$, zero off the band, have square-integrable weak derivatives. Reflection about $r$ makes their Fourier transforms conjugates up to a common time-dependent phase. This gives identical free Kijowski arrival densities at the entrance, as in the timing model.

For $B(x)=1+Ax^2$ the conversion probability and above-parent fraction among conversions are the same for both states,

$$
 N_\pm=\eta\mathcal P,\qquad \mathcal P=\frac{(B,n)}{Z}\in(6.5,6.6),
 \qquad \frac{(B,T_1)}{(B,n)}\in(0.579,0.581).
$$

The even part contributes zero to transfer because $(B,t)=0$. The probability-weighted transfer $\Delta_\pm$ therefore satisfies

$$
 \frac{\Delta_\pm}{\Omega N_\pm}
 =\pm(1-v)\frac{3000(-\det\mathcal M)}{Z\mathcal P}.
$$

Its absolute value after this normalization is between **0.32 and 0.54 parts per billion**. Rounding the moment ratios or determinant coefficients when preparing a state can spoil exact equality. These specially chosen states differ from the original timing pair. They illustrate an ambiguity of the regulated model, with no claim about cosmological heating or the probability of preparing such states.

## Controlling the determinant

In the first Born term set $\tau=\sqrt y$, $D=1+y$. Map $u\in[-1,1]$ affinely onto $\tau\in[\sqrt{0.005},\sqrt{0.835}]$ with radius $\ell=(\sqrt{0.835}-\sqrt{0.005})/2$. Write the signed outgoing momentum as $d\sqrt{2m}\,e z$ with $z\in[-1,1]$. For $n,t$ take $e=\sqrt D$ and for $T_1$ take $e=\tau$. The restriction $S>1$ is thus a change of integration range, avoiding the error of sampling a step function. Put

$$
 S=D-e^2z^2,\qquad \xi=q\sqrt{2m}(\tau-ez),\qquad
 W(\xi)=\int_0^1\sin^2(\pi w)\cos[\xi(w-1/2)]\,dw
 =\frac{\sin a}{2a[1-(a/\pi)^2]},\quad a=\xi/2.
$$

Use the entire extension at the removable singularities. The program checks that the denominators exclude zero at the quadrature nodes. The signed momentum accounts for both directions and cancels the inverse outgoing speed in the spectral integration. Changing $x$ to $\tau$ cancels the inverse incident speed. For each test polynomial $g=p_j,1,x^2$ the resulting Born moment is

$$
 \frac{m q^2\ell}{\pi h}
 \int_{-1}^1du\int_{-1}^1dz\,
 e(1-x^2)^2g(x)(S+v)W(\xi)^2\,b(S),
$$

with $b=1$ for both count columns and $b=S-1$ for transfer.

The tensor Gauss rule uses 80 nodes per variable. The code verifies all Legendre roots by disjoint sign changes and bounds their weights by $2(1-z^2)/[80P_{79}(z)]^2$. On the two Bernstein ellipses of parameter 2, $|z|\le1.25$, $|\tau|<1.03$, $|\operatorname{Im}\tau|<0.32$, $\operatorname{Re}D>0.89$, $|e|<1.44$, $|x|<3.57$, $|S|<5.3$ and $|\xi|<30$. The integral representation gives $|W|^2\le\exp(30)/4$. The absolute coefficient sum evaluated at $|x|=3.57$ bounds each weighted test by $1.2\times10^8$. Including $e$ the prefactor is below 104, so $\exp(60)$ bounds the absolute integrand. The univariate Chebyshev tail past degree 159 is at most $4\exp(60)2^{-160}$. Both integration and the positive Gauss rule have norm 2. Exactness through degree 159 and telescoping in the two variables give a total error at most $64\exp(60)2^{-160}<10^{-19}$ per entry.

For repeated interactions let $u_i=\sqrt{2y/m}$ and use the [timing estimate](../HDBLAST_TIMING_20261215/README.md),

$$
 Y=\frac{\sqrt{2mD}}{2\pi}(2D/3+v),\quad
 R=\frac{\sqrt{2m(4-D)}}{2\pi}[D+v+(4-D)/3],\quad
 \beta=\frac{\eta q^2(Y+R)}{4u_i}<2\times10^{-5}.
$$

The parent correction in sup norm is at most $\beta/(1-\beta)$. Each outgoing overlap at Born order is bounded by $q/2$, and its correction by $(q/2)\beta/(1-\beta)$. Bounding the absolute difference of the squared magnitudes **before** summing directions and integrating gives the error bound

$$
 E(x)=\frac{q^2Y}{2u_i}[(1-\beta)^{-2}-1]
$$

for every column since the indicator and $S-1$ have magnitude at most one on the open support. The code bounds $(|g|,E)$ by interval arithmetic on 2,048 equal cells. For the first three rows the respective radii are below $2.90,2.58,2.39$ times $10^{-6}$. Adding the errors to the Born intervals encloses all nine entries. The determinant is affine in each entry separately, so the hull of its values at the 512 corners encloses the full range. This avoids requiring any error cancellation between different moments.

Run with Python and mpmath from this directory. All checks use interval comparisons before display rounding. The result relies on the stated analytical bounds and the implementation of interval arithmetic.

~~~sh
python3 -I -B basis.py
~~~
