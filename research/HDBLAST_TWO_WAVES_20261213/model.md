# Two waves and a shared population in each region

## Starting point

HDblast asks whether a higher-dimensional event could transfer energy to a receiving shell. Here the only connection to that event is the **prescribed incident amplitude** $j(t)$ of either archived pulse. We solve for the reflected flux, shell and matter together. We do not feed a changed reflection back into the emitter. See the [input derivation](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/input.md) and [one-wave model](https://github.com/maldonado-research/HDblast/blob/050d588fefa7e63759f7666a0aed116429caa82d/research/HDBLAST_FIRST_SCREENING_20261212/model.md).

Proper time from contact in units of $L=50$ micrometres is $t$. We use natural units, $M_4=2.435\times10^{18}$ GeV and densities in units $6M_4^2/L^2$. Write $\alpha=a/a_0$, $\epsilon=2\times10^{-25}$, $E_0=\sqrt{6\epsilon}M_4/L$, $\Omega_0=\sqrt{qE_0}$, $q=.303$, $\mu=m/\Omega_0\simeq.286119$ for a trial mass of .511 MeV, $\lambda=L\Omega_0\simeq452540941.06$ and $s=\lambda t$. Below a prime denotes $d/ds$ and a dot denotes $d/dt$. Some subsidiary proofs explicitly change clocks.

Use the contact state and linearly interpolated incident knots from the prepared file `base/base/input.json`. Both positive helicities see $B=5.201356182053545\times10^9$. The only initial wave energy is magnetic,

$$
 x_3(0)=\sqrt{(1-f)10^{-35}},\quad x_{12}(0)=\sqrt{f10^{-35}},
 \quad y_3(0)=y_{12}(0)=0 .
$$

These amplitudes use the Cloud 8 scaling. There is no initial particle population or inert energy reserve. In the two-wave system $f=.001$ unless varied, so $\epsilon\sum W_n(0)=10^{-60}$ with $W_n=(x_n^2+y_n^2)/2$. A reduced single-mode comparison drops $x_3$ entirely, leaving total seed density $10^{-63}$. The tiny change in initial shell mass is unresolved in binary64.

## Where each current acts

A cell $i$ of volume fraction $w_i$ has a row $h_i$ specifying the electric combination $Y_i=h_i\cdot y$ seen locally, in physical units $E_i/E_0=Y_i/\alpha^2$. Each cell carries its own population with conduction current $j_i$ and birth current $j_{b,i}$. The mode currents obey

$$
 \mathcal J_n=\sum_i w_i h_{i,n}(j_i+j_{b,i}),\qquad
 x_n'=\frac{n y_n}{a\lambda},\qquad
 y_n'=\frac{Bu-n/a}{\lambda}x_n-\frac{\mathcal J_n}{\alpha}.
$$

For any electric amplitudes this transpose ensures $\sum y_n\mathcal J_n=\sum w_iY_i(j_i+j_{b,i})$. The primary rows are $(1,\pm\zeta)$ with equal weights and $\zeta=1$. For an individual cell the current then acts only on that cell's field. The magnetic drive still couples them. Varying $\zeta$ varies the response to the shorter wave. At zero the cells coincide and only the longer wave drives the charges. Zero response of **both** modes is a separate control.

This is a projection of the local response onto two amplitudes. It assumes aligned local axes, no transport, no redistribution into omitted harmonics and no magnetic deflection. The choice $\zeta<1$ represents a reduced projection on the species. It is not derived for two harmonics of ordinary electromagnetism. A [spatial test](spatial.md) uses a smooth, single harmonic 12 of amplitude $\sqrt{11}\,t_h^5$, with $t_h$ uniform on $[0,1]$. It retains independent populations on Gauss–Legendre volume nodes and projects back to that harmonic. The local maximum uses the exact endpoint of the profile. The root mean square field uses its unit norm.

## Particle dynamics

In each cell use $d\eta=ds/\alpha$, $dA_i=Y_i d\eta$. At birth keep the canonical label $A_b$ and transverse squared momentum $\ell^2=|Y_b|z/\pi$. The local constant electric field approximation gives the weight of **both** charges

$$
 dC=\frac{q^2}{2\pi^3}|Y_b|^2
 \exp\left[-\frac{\pi\mu^2\alpha_b^2}{|Y_b|}\right]
 e^{-z}\,dz\,d\eta_b\,P_{\rm rem},\qquad z\ge0 .
$$

For fresh labels $P_{\rm rem}=1$. The surveyed first interval ends at the first local electric zero after appreciable production. A sign change before any appreciable births can shift which labels have technically been crossed. Exponentially suppressed production on the tiny preliminary lobe is omitted. In the main mixed runs its sampled magnitude in the minus cell before the early sign change was below $5\times10^{-13}$.

The continuation assumes complete loss of phase information. At a repeated label it uses
$$
 P_{\rm rem}=\prod_{j<b}\left(1-2\exp[-\pi(\mu^2\alpha_j^2+\ell^2)/|Y_j|]\right)
$$
over earlier passages through that same $A_b$. This follows from the occupation update $f_{\rm new}=f_{\rm old}+(1-2f_{\rm old})P$. The [preceding study](https://doi.org/10.5281/zenodo.25138060) discusses the coherent alternative. The code interpolates magnitude and radius in potential on each earlier monotone branch between the first and last retained births, using no correction outside. It rejects negative increments. A comparison sets the factor to one throughout while keeping the accumulated currents. Neither extension tests coherent interference.

For $b=A_i-A_b$ and $\omega^2=b^2+\ell^2+\mu^2\alpha^2$ use
$$
 D_i=\int\omega\,dC,\quad j_i=\int\frac b\omega dC,\quad
 M_i=\int\frac{\mu^2\alpha}{\omega}dC,\quad
 Y_i j_{b,i}=\frac{d}{d\eta}\int\omega_b\,dC .
$$
Here $\omega_b$ is the energy at creation, so the last derivative adds just the new arrivals. At zero field the birth current is zero. The tabled pair count is the volume mean of $\int dC/2$. Write $D,M$ for volume averages. The code also computes longitudinal and single-axis transverse pressures using $b^2/\omega$ and $\ell^2/(2\omega)$. They are local-axis diagnostics. The background uses only their trace.

## Which energy changes hands?

$$
 R_n'=\frac{Bu x_n y_n}{\lambda},\quad
 K_n'=\frac{y_n\mathcal J_n}{\alpha},\qquad
 W_n-W_n(0)=R_n-K_n,\qquad
 D=\sum_n K_n+\int M\,d\alpha .
$$

The scalar supplies $R_n$. Positive $K_n$ is work by the mode on particles. Negative $K_n$ credits the mode. The quoted current contribution to the long wave is $-K_3/W_3$ at a specified event. It is a signed accounting ratio. It does not tag individual particles or measure a fraction of the shell converted to radiation.

The density entering the shell is $r=\epsilon(\sum W_n+D)/\alpha^4$, trace $\mathcal T=\epsilon\alpha M/\alpha^4$ and scalar load $G=\epsilon B\sum x_n y_n/\alpha^4$. For $v=\phi/.0012$, $V=.01272v^2(3-2v)$ and $b_s=95[(10^6\phi)^2+.01]^{-.1}/[1+(10^6\phi/69)^2]$, put $e=V+u^2/2+r$, $F=j^2$, $P=(j-b_s u)^2$. The [solver](waves.cpp) evolves the gap mass $m_g$ and background via

$$
\begin{aligned}
 \dot a&=aH,\qquad \dot\phi=u,\qquad
 \dot u=2b_s j-(b_s^2+3H)u-V_\phi-G,\\
 \dot H&=a^{-2}-2m_g/a^4-(1+e)(3u^2+4r-\mathcal T)-F-P,\\
 \dot m_g&=-2a^4[(1+e+H)F-(1+e-H)P].
\end{aligned}
$$

We check $H^2+a^{-2}=e(2+e)+m_g/a^4$, $\dot e=F-P-H(3u^2+4r-\mathcal T)$ and the [impulse identity](neutral.md) with the extra factor $\epsilon$ on the magnetic terms in this normalization. When $r$ is tiny, its direct gravitational effect is below arithmetic resolution. The response of the unscreened short wave on the scalar is resolved.

## Discretization and recorded checks

Each step consists of two classical RK4 half steps surrounding a kinetic step at the intermediate radius. The small particle energy and mass derivative in the gravitational terms are held at their incoming values through the classical half steps. The solver iterates the two electric midpoints together. For each existing cohort it uses $(b_i+b_f)/(\omega_i+\omega_f)$ as the discrete derivative of energy. A new cohort is born halfway through the impulse and is charged its full final energy, including half-step acceleration. Its rest and transverse cost at birth is tracked separately. The mean work and the sum of modal work are computed separately.

The default transverse integral uses six Laguerre nodes. We skip an entire birth interval below weight $10^{-38}$ before transverse quadrature and occupation corrections. The script [survey.py](survey.py) locates zeros and extrema using cubic splines through sampled fields. It differentiates the interpolated field for peak timing, avoiding sensitivity to pointwise current quadrature right at birth. Event states use neighboring rows and a cubic interpolant. Counts refer to extrema after the field first exceeds $.001E_0$ in magnitude. The proof in [screen.md](screen.md) uses a threshold on the comoving field. The recorded maxima and residuals are mesh diagnostics, which can include one sample past an interpolated endpoint.

In [results.json](results.json), each case includes options, event, endpoint, local extrema, diagnostics and selected peak or dip data. Selected cases include decimated curves for plotting. The two-mode work residuals divide by $1+W_n+|R_n|+|K_n|$. Total wave plus matter balance divides by $1+D+\sum W_n$. Matter and pressure residuals divide by $1+D$, and projection error by one plus absolute total particle work. Shell, junction and impulse errors are absolute. The checks are useful even when a mode crosses zero. They do not enclose discretization error or certify the physical approximation.
