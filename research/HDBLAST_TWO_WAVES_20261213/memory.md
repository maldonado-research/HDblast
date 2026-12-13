# Why the isolated harmonic 12 turns before zero

In four independent integrations, the electric field peaks near $0.037 E_0$, falls by a factor of 6 to 10, and starts to rise again. The first dip stays above zero. The drive changes as the scalar accelerates, helping the magnetic field overcome the current from earlier pairs. We can bound the dip from below once the descending field passes a specified value. The proof takes the state at that crossing as a hypothesis.

The [shell model and units](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/model.md) carry over with harmonic 12 alone. Choose $x(0)=\sqrt{f\,10^{-35}}$, $y(0)=0$ and no charges. The smaller seed tests the same initial amplitude of harmonic 12 as the mixed calculation, with harmonic 3 absent. Fields in the table are $E/E_0=y/\alpha^2$, times are $s=\lambda t$ from contact and $t$ is proper time in units of $L$. Input labels 0 and 1 refer to [the two incident signals](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/input.json) at resolution 16384.

| Signal | $f$ | Peak | Peak time | First dip | Dip time | Conditional floor |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | .03696883 | 406939 | .00500216 | 434922 | .00448 |
| 0 | .001 | .03703868 | 441672 | .00375717 | 472523 | .00316 |
| 1 | 1 | .03689663 | 399535 | .00598966 | 425705 | .00544 |
| 1 | .001 | .03700177 | 434488 | .00441717 | 463758 | .00389 |

## Tracking the changing drive

Write $dT=ds/\alpha$ and use a dot for $d/dT$ here. Define

$$
c=\frac{12}{a_0\lambda},\quad g=\frac{\alpha(Bu-12/a)}{\lambda},
\quad C=\frac{q^2}{2\pi^3},\quad b=\pi\mu^2\alpha^2 .
$$

In this note $N$ counts **both charges** and equals twice the scaled pair count in the shell model. On the positive lobe the wave, potential and source satisfy

$$
\dot A=y,\quad x=x(0)+cA,\quad \dot y=gx-J-J_b,\quad
\dot N=R(y,\alpha)=C y^2 e^{-b/y}.
$$

Let $K=J+J_b-N$ capture the difference from an instantaneous unit speed source with free creation. Then $\ddot y=cgy+x\dot g-R-\dot K$. Take $V=\int_0^y R(z,\alpha)dz=C y^3 E_4(b/y)$, where $E_n(w)=\int_1^\infty e^{-wt}t^{-n}dt$. Its partial derivative is $V_\alpha=-2\pi\mu^2 C\alpha y^2 E_3(b/y)$. Differentiation gives

$$
d\left(\frac{cgy^2-\dot y^2}{2}-V\right)
=\left(\frac{cy^2}{2}-x\dot y\right)dg -V_\alpha\,d\alpha+\dot y\,dK .
$$

The quantity in parentheses on the left cannot be positive at a zero. Between the rising $y=.001$ and the minimum of $y/\alpha^2$, the first integral on the right contributes **99.77 to 99.91 percent** of the final $cgy^2/2$ in the fine integrations. The current correction contributes 0.11 to 0.28 percent. The initial value, the radius term and the small final $\dot y^2/2+V$ complete the account. The relative residual is below $1.1\times10^{-9}$ on the fine meshes. This decomposition is evaluated on the evolving solutions. Freezing the drive would also change the particle history.

## Conditional bound on the first dip

Suppose the physical field is descending when $y=.010$ at $s=s_*$. Assume the following boxes at that crossing. They were chosen after pilot runs and checked on both meshes. The computation up to the crossing has no rigorous error enclosure.

| Signal | $f$ | $S$ | $X$ | $U$ | $u_-$ | Time bound rounded up |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 422100 | 4.301 | 8.406 | .1521 | 14515 |
| 0 | .001 | 456540 | 4.258 | 8.489 | .1541 | 18172 |
| 1 | 1 | 415025 | 4.347 | 8.321 | .1500 | 12345 |
| 1 | .001 | 449510 | 4.281 | 8.445 | .1530 | 16030 |

$$
S-20\le s_*\le S,\quad X\le10^6 x_*\le4.4,\quad
0\le10^6N_*\le U,\quad 0\le D_*\le1,\quad u_-\le u_*\le.155 ,
$$

$$
.99999\le\alpha_*\le1,\quad -.013\le H_*\le-.011,\quad
80\le10^6\phi_*\le100,\quad 9\le m_{g*}\le12 .
$$

Continue the local charged model over at most 20000 units of $s$ or until the physical field first stops descending. Write $z=A-A_*$. Work while $0<y\le .010$ and $0\le z\le100$. The shell bounds justified below give $H<0$, $\alpha\ge.9999$, $a\ge4.699$ and $u\ge u_-$. Thus physical descent enforces comoving descent and

$$
g\ge g_-=\frac{.9999(5201356180\,u_--12/4.699)}{452540942},
\qquad 5.6419\times10^{-9}\le c\le5.642\times10^{-9}.
$$

Each charge has longitudinal speed at most one, so $J\le N$. The new charge count per unit potential is $p=Cy e^{-b/y}<p_*=1.1\times10^{-16}$. Indeed $C<.001481$, $b/y>25.69$ and the first 55 positive terms in the series for $\exp(25.69)$ exceed $1.4\times10^{11}$. The mean birth energy is at most $\sqrt{\mu^2+.010/\pi}<.30$ by concavity, so $J_b\le .30p_*$. Consequently

$$
\frac{d(y^2/2)}{dz}=\dot y\ge -d+Gz,\quad
d=10^{-6}(U-g_-X)+.30p_*,\quad G=5.6419\times10^{-9}g_--p_* .
$$

For each row $G>0$ and $0<d/G<100$. Integration gives

$$
y^2\ge m^2+G(z-d/G)^2,\qquad m^2=.010^2-d^2/G>0 .
$$

In particular $y/\alpha^2\ge m$. At $z=d/G$ the comoving derivative would be nonnegative and the physical derivative strictly positive. Integrate $ds/dz=\alpha/y$ up to this limit. The elapsed time before the first stationary point is bounded above by

$$
\frac{1}{\sqrt G}\operatorname{asinh}\left(\frac{d}{m\sqrt G}\right)<19000 .
$$

This fits inside the assumed time window. The displayed floors round $m$ downward. The comparison only requires a speed bound on old charges and an upper bound on the new count and birth cost. The proof applies to this single harmonic with the specified local source. It does not cover currents from other patches, quantum coherence or transport.

### Checking the shell bounds

For every row all incident knots bracketing $[S-20,S+20000]$ lie in $1.7\le j\le3.1$, so linear interpolation preserves that interval. Use the [shell equations](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/model.md) in $t$ over $\Delta t<4.42\times10^{-5}$. To close a continuation argument, assume temporarily

$$
-.02\le H\le0,\quad .9999\le\alpha\le1,\quad 7\le m_g\le14,\quad
80\le10^6\phi\le115,\quad u_-\le u\le.17 .
$$

Here $x=x_*+cz<5\times10^{-6}$. By contraction, the mass work is nonpositive and the increase in $W+D$ is bounded by $20000(B/\lambda)(.17)(5\times10^{-6})(.010)<.002$. Hence $W+D<2$, $0\le\alpha M\le D$, and the shell energy correction $r$ is below $10^{-23}$. The scalar drain has magnitude below $10^{-21}$. These bounds also cover dropping those terms in the numerical background integration.

The rolling coupling obeys $9<b_s<17$ throughout the scalar interval. At $u=u_-$ the scalar acceleration exceeds $3.4b_s-.155 b_s^2-6-10^{-21}>0$ by concavity and the two endpoint values. Everywhere its upper bound is $106$, so $u<.16$ and $10^6\phi<108$. With $F,P\le3.1^2$ and shell energy $e<.02$, the equations give $-20<dH/dt<0$ and $|dm_g/dt|<22000$. Neither variable reaches its outer bounds. Finally $\alpha\ge .99999\exp(-.02\Delta t)>.9999$. This closes the assumed bounds until a turn or one of the other stopping conditions. The quadratic comparison excludes reaching zero or the time or potential limits first.

## Independent numerical method

[The Python solver](memory.py) integrates the birth history in time. Let $dN=R\,ds_b/\alpha_b$ after integrating the transverse distribution. For lag $\delta=A-A_b$, $r=\sqrt{\delta^2+\mu^2\alpha^2}$ and positive birth field $y_b$, integrating over exponentially distributed transverse labels gives

$$
M_1=\langle1/\omega\rangle=\frac{\pi}{\sqrt{y_b}}\operatorname{erfcx}\left(r\sqrt{\pi/y_b}\right),
\quad L=\langle\omega\rangle=r+\frac{y_b M_1}{2\pi}.
$$

These are the [earlier kernels](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/validate.md) with the mass evaluated at observation. The code computes $J=\int\delta M_1 dN$, $D=\int L dN$ and $J_b=pL(0,y)$. The scalar and shell use classical Runge–Kutta with substeps at every incident knot, ignoring the tiny direct terms in the background. The uncharged startup reaches $y=.001$ before the history calculation begins. The corresponding production exponent exceeds 257. Four uncharged startup samples initialize an Adams–Bashforth predictor with two Adams–Moulton corrections. The history integrals use the predicted observation potential. The upper endpoint trapezoid corrections for $J,N,D$ retain the $h^2$ term. For $J$ we also retain the pure lag part of the $h^4$ term, $h^4(dN/ds)(dA/ds)^3\langle\omega_b^{-3}\rangle/240$, with $\langle\omega_b^{-3}\rangle=2\pi(1/(\mu\alpha)-M_1(0,y))/y$. No convergence order is assumed.

Halving $h$ from 4 to 2 and the background cap from 24 to 12 changes the four dip fields by less than $4.4\times10^{-8}$ and the times by less than $.11$. The work residual through the mesh point just past the dip is below $7\times10^{-13}$ on the fine mesh. This is numerical agreement under refinement. The source law and the identification of the charged species remain assumptions.

Run the following from this directory with NumPy and SciPy installed to compare against [the saved numbers](memory.json).

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B memory.py
~~~

The [rational checker](floor.py) verifies the conditional inequalities, the incident envelope and the rounding of the floors and time bounds. It uses a positive partial sum for the hyperbolic sine. The state at the crossing remains a numerical hypothesis.
