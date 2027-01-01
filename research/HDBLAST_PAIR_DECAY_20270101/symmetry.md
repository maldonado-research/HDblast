# Can a spherical wall send a radial wave back at an angle?

[Study](README.md) · [Flat decay law](decay.md) · [Calculation](symmetry.py) · [Table](symmetry.csv)

**A radial input stays radial in the coherent scalar response of a rotationally invariant wall. Two emitted quanta can each carry angular momentum while their joint state has zero total angular momentum.** Even that pair channel can send some of its energy exactly along the normal. The distinction matters when identifying an early return with coherent reflection.

## Which symmetry survives expansion?

Let the bulk metric be a two-dimensional metric plus $r^2 d\Omega_3^2$, with $r$ depending only on the two nonangular coordinates. A spherical wall may move arbitrarily in this geometry. Suppose the equations, wall state and preparation respect $SO(4)$, the rotation group of its spatial three-sphere. The scalar harmonics of degree $\ell$ form an irreducible space of dimension $d_\ell=(\ell+1)^2$. They are the restrictions of harmonic homogeneous polynomials of degree $\ell$ in four variables. Removing traces gives $\binom{\ell+3}{3}-\binom{\ell+1}{3}=d_\ell$.

Any rotation-invariant linear response commutes with rotations. Schur's lemma gives its angular matrix in a real orthonormal basis,

$$
 K_{\ell a,\ell' b}(\tau,\tau')=
 \delta_{\ell\ell'}\delta_{ab} K_\ell(\tau,\tau').
$$

The time kernel can have memory and mix frequencies. A radial source has only $\ell=0$. Even a nonlinear classical evolution preserves this symmetry for exactly invariant initial data if the solution is unique. Growing angular perturbations would require seeds. The same selection rule applies to the exclusive amplitude for one incident scalar to give one outgoing scalar while the rest of the system begins and ends in singlets. An unobserved excited wall or additional particles can carry compensating angular momentum.

This gives a diagnostic. An oblique component of the **mean field** from such a source requires a violation of these hypotheses. An oblique component in the **energy** can arise through field correlations in a perfectly invariant state. Unitarity of a closed system sums probabilities over all final channels. It allows a reduced coherent amplitude. Energy exchange with a moving or driven wall also has to enter the energy budget.

## The angular signature of a pair

At radius $R$ write $V=2\pi^2R^3$, and normalize real harmonics with the physical volume measure $dV$. A spatially uniform quantum of a wall scalar $S$ has angular wavefunction $1/\sqrt V$. For a local interaction $g S\phi^2/2$, the two daughter modes enter through

$$
 \frac{1}{\sqrt V}\int Y_{\ell a}Y_{\ell' b}\,dV
 =\frac{\delta_{\ell\ell'}\delta_{ab}}{\sqrt V}.
$$

Thus the pair at fixed degree occupies the singlet $d_\ell^{-1/2}\sum_a |\ell a\rangle|\ell a\rangle$. Summing squared amplitudes gives **one factor of $d_\ell$**. Tracing over either daughter gives the identity divided by $d_\ell$. On a flat patch the corresponding rule in a plane-wave basis is opposite tangential momenta. The two normal momenta can both point into the gap, with the wall taking the recoil.

There is a sharper test than uniform single-particle intensity. For an ideal angular measurement after selecting the same degree on both legs, let $\gamma$ be their angular separation and $n=\ell+1$. The singlet wavefunction is $1/n$ times the projector kernel

$$
 \sum_a Y_{\ell a}(\Omega)Y_{\ell a}(\Omega')
 =\frac nV\frac{\sin(n\gamma)}{\sin\gamma}.
$$

The regular radial eigenfunction on the unit sphere solves $f''+2\cot\gamma\, f'+(n^2-1)f=0$. Multiplying $f$ by $\sin\gamma$ reduces this to the harmonic oscillator equation. The coincidence value $n^2/V$ fixes the normalization. Squaring the wavefunction and integrating over the first position and the directions about it gives

$$
 \Pr(\gamma\in d\gamma\mid\ell)=\frac{2}{\pi}\sin^2(n\gamma)\,d\gamma,
 \qquad 0\le\gamma\le\pi .
$$

Independent uniform positions would give $2\sin^2\gamma/\pi$ for every degree. The projection onto a degree matters because amplitudes from unresolved degrees can interfere. An individual detection record can be anisotropic. The invariant expectation has zero mean tangential current and equal tangential pressures. Representing one burst by a smooth gas additionally assumes sufficient averaging and negligible relevant interference and stress fluctuations.

## A static model with a finite radius

To compute the allowed weights, freeze the geometry to
$ds^2=-d\tau^2+dz^2+R^2d\Omega_3^2$, $z\ge0$, with one wall at $z=0$. This product spacetime retains the exact sphere spectrum and an open normal direction. Take the daughter field to be minimally coupled, massless and initially in its vacuum. Use a weakly coupled monochromatic parent of rest energy $m$ in units $\hbar=c=1$. Take $\partial_z\phi=\kappa\phi$ with $\kappa>0$. The continuum normal modes normalized to $\delta(p-p')$ are

$$
 u_p(z)=\sqrt{2/\pi}\,
 \frac{p\cos(pz)+\kappa\sin(pz)}{\sqrt{p^2+\kappa^2}},
 \qquad E^2=p^2+q_\ell^2,\qquad q_\ell=\sqrt{\ell(\ell+2)}/R.
$$

Set $L=Rm$, $h=\kappa/m$, $t=q_\ell/m$, $e=E_1/m$. Time translation invariance enforces $E_2/m=1-e$. The wall factor $|u_p(0)|^2$ and $dp/E=dE/p$ give

$$
 H_h(e,t)=\frac{\sqrt{e^2-t^2}}{e^2-t^2+h^2},\quad
 W_h(e,t)=H_h(e,t)H_h(1-e,t),\quad
 J_h(t)=\int_t^{1-t} W_h(e,t)\,de .
$$

Set $J_h(t)=0$ for $t\ge1/2$. With canonical field normalizations, the leading partial width into one face is

$$
 \Gamma_\ell =
 \frac{2\pi g^2 d_\ell}{2!\,2m V}
 \int_0^\infty\!\!\int_0^\infty
 \delta(m-E_1-E_2)
 \prod_{i=1}^2\frac{|u_{p_i}(0)|^2 dp_i}{2 E_i}
 =\frac{g^2 m}{4\pi^3 L^3}d_\ell J_h(t).
$$

Each pair carries energy $m$, so the fraction of **pair energy** in degree zero is

$$
 B_0=\frac{J_h(0)}{D_L},\qquad
 D_L=\sum_{n\ge1} n^2 J_h\left(\sqrt{n^2-1}/L\right).
$$

Conversion of incident power into parents, their lifetime and competing losses are separate inputs. For $L\le 2\sqrt3$ every emitted pair is radial. New channels open continuously since $J_h(t)\sim\pi(1-2t)^2/(8h^4)$ as $t\uparrow 1/2$. This follows by integrating $\sqrt{(e-t)(1-t-e)}/h^4$ at leading order.

Partial fractions give

$$
 J_h(0)=\frac{(1+2h^2)\log(1+h^{-2})-2h\arctan(1/h)}{1+4h^2}.
$$

At fixed $h>0$ the bounded continuous $J_h$ makes $D_L/L^3$ a Riemann sum tending to the flat phase integral $Z_h=\int_0^{1/2} t^2J_h(t)\,dt$. Hence $L^3 B_0\to J_h(0)/Z_h$.

**The Neumann limit depends on order.** Keep $L$ finite and take $h\downarrow0$. Then $J_h(0)\sim 2\log(1/h)$ because one daughter can be arbitrarily soft. For each open $t>0$, setting $h=0$ in $W_h$ gives an integrable inverse square root at either endpoint and bounds all $h>0$ integrands from above. Only finitely many such channels are open. The leading-order fractions therefore satisfy

$$
 \lim_{L\to\infty}\lim_{h\downarrow0} B_0=1,\qquad
 \lim_{h\downarrow0}\lim_{L\to\infty} B_0=0 .
$$

At exactly $h=0$ the compact radial width diverges. The first limit describes ratios computed with a regulator. A physical prediction there needs an infrared treatment and a check that perturbation theory remains valid.

## Resolving the first angular gap

For an outgoing packet the normal group speed is $\mu=p/E$. The fastest nonradial branch has $t_1=\sqrt3/L$ and supremum energy fraction $1-t_1$. Thus the distribution has no energy at speed deficits strictly between zero and

$$
 \Delta_L=1-\sqrt{1-[t_1/(1-t_1)]^2}
 \sim \frac{3}{2L^2}.
$$

The gap is set to one when only degree zero is open. At $h=0.1$ the integral gives $Z_h\simeq 0.07862895525$, in agreement with the [flat calculation](decay.csv). The [finite sums](symmetry.csv) give $L^3B_0\to53.9681472$ in the large-radius limit.

| $Rm$ | Highest open degree | Radial energy fraction $B_0$ | $L^3 B_0$ | Gap $\Delta_L$ |
|---:|---:|---:|---:|---:|
| 3 | 0 | 1 | 27 | 1 |
| 4 | 1 | 0.392409 | 25.1142 | 0.354438 |
| 10 | 4 | 0.0506590 | 50.6590 | 0.0221892 |
| 40 | 19 | 0.000844664 | 54.0585 | 0.00102481 |
| 160 | 79 | 0.0000131727 | 53.9555 | 0.0000598850 |
| 1,280 | 639 | $2.57339\times10^{-8}$ | 53.9679 | $9.18011\times10^{-7}$ |

**How much can the continuum miss near the normal?** Let $F_L(s)$ denote the fraction of pair energy with $\sqrt{1-\mu^2}\le s$. Thus $F_L(0)=B_0$. For $0<s\le1$, replace each $J_h(t)$ in the sum by $2\int_{t/s}^{1-t}eW_h(e,t)\,de$ and divide by $D_L$, using zero for empty intervals. The factor $2e$ counts the energy of both daughters by exchange symmetry.

For $s=\lambda/L$ with fixed positive $\lambda$, only finitely many degrees contribute. Writing $a_n=\sqrt{n^2-1}$ gives

$$
 \lim_{L\to\infty}L^3 F_L(\lambda/L)
 =\frac{2}{Z_h}\sum_{a_n<\lambda} n^2
 \int_{a_n/\lambda}^{1}eW_h(e,0)\,de .
$$

Taking the continuum first replaces this sum by $2\lambda^3\int_0^1 e^4 W_h(e,0)\,de/(3Z_h)$, from integrating $t^2$ up to $se$ for small $s$. At $h=0.1$, $\lambda=4$ these limits are **502.929 and 456.216**. The sphere puts 10.24% more energy in this shrinking interval even though both fractions vanish. Such a narrow radial signal is compatible with either coherent reflection or pair emission.

The angular selection rule applies on a moving sphere. The widths and gap above depend on the static product metric, sharp parent energy and free normal continuum. In an expanding gravitating gap, changing radius, acceleration, finite bandwidth and propagation can change the signal. These group speeds alone do not predict a causal wavefront or a return time.

Run **python3 -IB symmetry.py** to check the [saved rows](symmetry.csv), or supply a new filename to write them. The code maps energy intervals with $u=\sin^2\theta$ and uses Fejér's first quadrature rule in $\theta$. Increasing from 64 to 128 nodes changes the reported nonzero quantities by less than $10^{-11}$ relatively in this run. The script also checks the exact radial integral and the threshold coefficient. This comparison tests numerical refinement, with no rigorous error enclosure. The table uses **RM** for $Rm$. The columns **sum_over_RM3**, **cap** and **scaled_cap** record $D_L/L^3$, $F_L(\min(1,4/L))$ and the latter times $L^3$.
