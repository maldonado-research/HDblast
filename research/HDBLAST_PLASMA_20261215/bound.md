# How much expansion does the lepton count require?

[Replay](bound.py) · [Sampled histories](bound.csv) · [Parent transport model](../HDBLAST_PORTAL_20261215/transport.md)

**With only the stated decay and its inverse, three of four one-way histories would need more energy for the leptons alone than the entire visible sector receives.** At fixed final count the minimum visible energy is 13,660.73 in the comoving units below. If each incoming production shell is empty, even arbitrary blocking of the decays cannot give 99% visible energy by an expansion factor of 1,000. For a narrower class with forward reactions only we can also prove that the delay ends.

These are conditional kinetic bounds. Earlier histories assumed immediate redistribution into a bath. A bath with extra number-changing processes can evade the count constraint. The calculation tests what happens if that assumption is removed while trying to retain the same energy and decay histories.

## What the reactions conserve

Use the [empty reference start](../HDBLAST_SEQUENCE_20261215/late.csv) with case 0-16384, drag 0.3, stretch 1, initial charge parameter 1/3, start $q_i=20$ and model sweep. Write $a=1$ initially, $n=\ln a$, $q=H/\Gamma_0$, $g=\Gamma_0/m=5.1\times10^{-7}$, $\mu=M_\psi/m=0.01$, $\eta=\Gamma_\psi/M_\psi$, $\kappa=\sqrt{1-4\mu^2}$. Use $N=160$ Dirac species (640 particle and antiparticle spin states) with a common kinetic mass, massless leptons ($g_L=12$ including antiparticles) and massless Higgs bosons ($g_H=4$). Set

$$
 \rho_0=3M_{\rm Pl}^2\Gamma_0^2,\qquad C=\rho_0/m^4=N\beta/(8\pi^2),\qquad
 \beta\simeq1.47738565 .
$$

Write $J=a^3\rho_\phi/\rho_0$ for the oscillating pressureless field. Use $D,V,W$ for parent, visible and hidden densities multiplied by $a^4/\rho_0$, with $W$ constant. Then $Y=aJ+D+V$, $q=\sqrt{Y+W}/a^2$, $J_i=q_i^2-W\simeq399.858104$, $D_i=V_i=0$. Let $U,L,B$ be parent, lepton and Higgs number densities multiplied by $ma^3/\rho_0$. Count particles and antiparticles positively, irrespective of charge.

Each parent crossing the source shell carries energy $m/2$, so the source contributes $-2\,dJ$ to $U$. Each $\psi\leftrightarrow L+H$ event changes the three counts in the proportions $\pm(-1,1,1)$. In the absence of other number changes,

$$
 2J+U+L=2J_i,\qquad B=L .
$$

This holds for net transfer of either sign. It does not rely on kinetic equilibrium, a specific decay rate or an initially unoccupied incoming shell at *later* crossings.

## A distribution-independent minimum energy

Let $k=ap/m$ and $f(k)$ be the lepton occupation averaged over angles and internal states. For free massless dispersion,

$$
 L=\frac{g_L}{2\pi^2 C}\int_0^\infty k^2 f(k)\,dk,\qquad
 V_L=\frac{g_L}{2\pi^2 C}\int_0^\infty k^3 f(k)\,dk .
$$

Set $R=(6\pi^2 C L/g_L)^{1/3}$. Filling the ball $k<R$ gives the required count. Since $0\le f\le1$, the integrand $k^2(k-R)(f-\mathbf 1_{k<R})$ is nonnegative. Its integral compares energies because the count difference vanishes. Therefore

$$
 V\ge V_L\ge F(L)=\tfrac34 LR,\qquad
 L\le L_{\rm cap}(V)=(4V/3)^{3/4}(g_L/(6\pi^2 C))^{1/4}.
$$

Allowing the leptons all 12 states and the entire energy budget makes this conservative. Constraints on flavor or a nonzero energy requirement for the bosons can tighten it. If $J,U\to0$, then $L\to799.7162071$ and $V$ must eventually reach at least $F(2J_i)=13{,}660.7251$ in the limit. Expansion leaves this comoving floor fixed but increases the comoving energy while massive components persist.

## Testing the earlier histories

The [one-way calculation](../HDBLAST_PORTAL_20261215/check.md) supplies the count of surviving parents per unit birth time. The replay integrates its losses directly to obtain $L$, then checks the count identity independently. In the isotropic, unblocked one-way model each massless daughter receives half the parent energy on average. The half-budget test therefore assumes no subsequent exchange of energy between the daughters. For general reactions, including angular selection by blocking, use the full budget.

| $\eta$ | First sample $F>V/2$ | First sample $F>V$ | Peak sampled $F/V$ | $V$ at $n=12$ | Final $F/V$ | Minimum count reduction at fixed final $V$ |
|---:|---:|---:|---:|---:|---:|---:|
| $10^{-10}$ | — | — | 0.3782 | 113166.05 | 0.1207 | 0% |
| $10^{-8}$ | 4.875 | 5.750 | 1.5762 | 9511.01 | 1.4363 | 23.78% |
| $10^{-6}$ | 3.125 | 4.000 | 2.7329 | 5033.58 | 2.7139 | 52.71% |
| $10^{-4}$ | 0.875 | 1.750 | 2.8524 | 4827.41 | 2.8298 | 54.17% |

The first samples use $n$ spaced by 0.125. A dash means no failure at the sampled times. The final column is $\max(0,1-L_{\rm cap}/L)$. It measures how much smaller the lepton count would have to be to fit that budget. Delaying the energy transfer can change the budget itself. Passing this integrated test leaves the local occupation at each momentum to be checked separately.

## A lower bound on the time to 99% visibility

Assume isotropic expansion and the same stress law as in the parent model. For each particle the comoving contribution to the trace is $(a\mu)^2/\sqrt{k^2+(a\mu)^2}\le a\mu$. Consequently

$$
 \frac{dY}{dn}=aJ+\frac{a^4}{\rho_0}(\rho_\psi-3p_\psi)\le Y,\qquad
 \frac{dY}{da}\le J+\mu U\le 2\mu J_i+(1-2\mu)J .
$$

Now add the hypothesis of an empty incoming parent shell at each new passage. Inverse reactions or scattering could refill it, in which case this time estimate needs revision. The source law gives

$$
 -\frac{d\ln J}{da}=\frac{\kappa}{a q}d\left(\frac{\beta q\Omega}{\kappa^2}\right)
 \ge b(a)=\frac{\kappa\sqrt a}{q_i}d\left(\frac{\beta q_i}{\kappa^2a^{3/2}}\right),
 \qquad d(x)=\frac{1-e^{-x}}x,\quad \Omega=\frac{aJ}{Y+W}.
$$

Indeed $Y\le aJ_i$ implies $q\le q_i a^{-3/2}$, $\Omega\le1$ and $d$ decreases. The function $b$ is positive and increasing. A rational upper sum gives $\int_1^\infty (J/J_i)\,da<12.3$. Hence

$$
 Y/J_i\le A(a)=\min(a,\ 0.02a+0.98\times13.3).
$$

To reproduce the upper sum, use $a_i=(i/500)^2$ for $500\le i\le5000$. Bound $b(a_i)$ from below by using $\kappa_-=0.99979$, $\beta_+=1.478$ and replacing $e^x$ in $d(x)=(1-1/e^x)/x$ by its degree-eight Taylor sum. Write this lower bound as $b_i$. From $u_0=1$, accumulate left rectangles $u\,\Delta a$ and update $u$ to $u/(1+z+z^2/2)$ rounded upward to a multiple of $10^{-17}$, where $z=b_i\Delta a$. This dominates the exponential survival. Add the tail $u/b_{5000}$ for $a\ge100$. The resulting rational sum is approximately 12.255216.

If $V/Y\ge0.99$, the residual $aJ+D\le0.01Y$ and $D\ge a\mu U$ imply

$$
 1-\frac{L}{2J_i}=\frac{2J+U}{2J_i}\le\frac{0.01Y}{2\mu aJ_i}\le\frac{A(a)}{2a}.
$$

Since $F(2J_i)/J_i=\tfrac32(20\beta J_i)^{1/3}>34.1$, the Pauli inequality requires

$$
 A(a)\ \ge\ Y/J_i\ \ge\ F(L)/J_i\ >\ 34.1\left(1-\frac{A(a)}{2a}\right)^{4/3}.
$$

For $a\le13.3$ the right side exceeds 13.3. For $13.3\le a\le1000$ subtract $A(a)$ from the right side. The difference is concave because the second derivative has the sign of $7(0.49\times13.3)/(3a)-2(0.99)<0$. It is positive at both endpoints, checked by cubing with rational arithmetic. Thus **99% visibility requires $n>\ln 1000\simeq6.908$** in this class, irrespective of the decay rate.

## Can the parents disappear despite blocking?

Yes, asymptotically in a restricted forward model. Assume continued expansion, no inverse processes, no scattering, no stable parent component, free streaming between production and decay, and isotropic rest-frame decays with positive common width. Allow Pauli blocking and a nonnegative Bose enhancement in a well-defined kinetic solution. Use occupation functions of momentum magnitude for each daughter state. The incoming shell is empty in this case.

A parent with comoving momentum $k\in[\kappa/2,\kappa a/2]$ samples a uniform daughter momentum interval of width $k$ with lower edge

$$
 k_-=\frac{\sqrt{k^2+(a\mu)^2}-k}{2}\ge\frac{a(1-\kappa)}4.
$$

For any individual lepton state the unweighted angular mean of $f_L$ is at most $2\pi^2 C(2J_i)/(k\,k_-^2)$ by the count integral. This vanishes uniformly as $a\to\infty$. Eventually the angular mean of $(1-f_L)(1+f_H)$ exceeds $1/2$. Since $E_\psi/m\le1/2$, the decay rate per $dn$ then exceeds $\eta\mu^2 a^{3/2}/(gq_i)$. At large $a$, the parents present at $a/2$ contribute at most $2J_i\exp[-c a^{3/2}]$ survivors for a constant $c>0$ obtained by integrating that rate. Later births contribute at most $2J(a/2)$, also exponentially suppressed in $a^{3/2}$ by the source bound. Thus $aU\to0$, $D\le aU/2\to0$, $aJ\to0$ and $V/Y\to1$.

The argument does not establish existence or uniqueness of the coupled solution. Inverse production can repopulate high momentum states. An exactly degenerate three-channel coupling can have stable combinations as discussed in the [mixing analysis](../HDBLAST_PORTAL_20261215/mixing.md). The reversible problem and the physical thermalization rate remain open.

## Replay and columns

Run `python3 -I -B bound.py` with NumPy. Add `--write` to regenerate the table or `--source PATH` to specify the parent research directory containing both input studies. The emission-time solver adapts [the earlier quadrature](../HDBLAST_PORTAL_20261215/check.py). It compares 8 nodes per interval of length 1/8 with 10 per interval of length 1/16, checks the stress integral and count identity, and compares all 388 energy-share samples against [the archived momentum solver](../HDBLAST_PORTAL_20261215/history.csv) to absolute tolerance 0.000016. The time bound uses separate rational arithmetic.

In [bound.csv](bound.csv), `field`, `gas` and `visible` are $aJ/Y,D/Y,V/Y$. The next columns carry $J,Y,V$, the two counts $U,L$, the radius $R$, the minimum $F$, the ratios $F/V,2F/V$, the minimum count reduction fraction and $L_{\rm cap}(V)$. Undefined initial ratios and reductions are stored as zero.
