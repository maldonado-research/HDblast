# Can a passing wave leave a permanent excitation?

**HDblast • 18 December 2026 • Preparation test**

Even a perfectly shaped incoming wave cannot leave permanent donor population in the static one-excitation model if it starts as a freely propagating wave far in the past. It can still load the donors temporarily. The largest possible signal in one narrow energy interval differs by more than four orders of magnitude between matched and slightly mismatched donors in our numerical example. The price is a very long preparation time.

Here the incoming wave is in the pair coordinate of the [common lattice](threshold.md). There is one excitation. The model in the [public study](https://maldonado-research.github.io/HDblast/pairs/) has additional degrees of freedom, including a separate passing particle. The conclusion about permanent capture is specific to the system and channel defined here.

## A sharp bound with a stated input

Let $H$ be the coupled Hamiltonian with $q=g^2/a=d$ and $H_0$ its decoupled version. In this note the subscript zero on $H_0$ means zero coupling. The perturbation connects two donor sites and two lattice sites, so it has finite rank. The free lattice spectrum is absolutely continuous by the momentum representation and the nonzero gradient of its dispersion almost everywhere. The free donors are discrete. The [Kato–Rosenblum theorem](https://arxiv.org/abs/2205.13204) gives a complete incoming wave operator
$$
 \Omega_-=\lim_{t\to-\infty} e^{itH}e^{-itH_0}P_{\rm ac}(H_0)
$$
in the strong topology. Its range is the absolutely continuous subspace of $H$ and it intertwines spectral projections. Thus a unit incoming free packet $\varphi$ gives the state $\psi=\Omega_-\varphi$ at time zero. It is orthogonal to every bound level, even a normalizable level exactly at a band edge.

For either donor, the transition amplitude from $\psi$ is the Fourier transform of an integrable mixed spectral density. Absolute continuity follows by Cauchy–Schwarz for spectral projections and total variation is finite by the same inequality on partitions. Both donor amplitudes vanish at late times by Riemann–Lebesgue. This excludes permanent capture. A lattice state prescribed at a finite instant with zero donor component can already contain bound-state overlap, so it need not satisfy this conclusion.

Fix an energy interval $I$ inside the band and a target time $t_*$. Write $D_-=(D_1-D_2)/\sqrt2$ and let $P_I$ be the coupled spectral projection. Maximizing over all unit incoming free packets supported on $I$ gives
$$
 \max_{\varphi}\ |\langle D_-,e^{-it_*H}\Omega_-\varphi\rangle|^2
   =\|P_I P_{\rm ac}(H)D_-\|^2
   =m_h(I)=\int_I f_h(E)\,dE,
$$
where $f_h$ is the odd spectral density of [the donor calculation](threshold.md). Cauchy–Schwarz gives the upper bound. For positive mass it is attained by taking the free incoming packet proportional to $\Omega_-^* e^{it_*H}P_I D_-$. This ideal optimization allows coherent shaping across all directions and energies. The target is the antisymmetric donor combination. Measuring both donors together gives at least this signal for that choice of packet, but is a different optimization.

## Compare the same incoming band

For a positive reference half-splitting $h$ choose
$$
 I_h=[\alpha h^2-\Delta_h,\alpha h^2+\Delta_h],\qquad
 \Delta_h=3\gamma h^3 ,
$$
using $\alpha\simeq5.55322$ and $\gamma\simeq46.9041$ from the fixed-coupling calculation. The same free lattice and interval apply to the control at exact matching. For a packet optimized for the split system, even the best matched response in this interval cannot exceed $m_0(I_h)$ in the odd readout.

As $h\downarrow0$ the detuned case integrates a Lorentzian over three half-widths each way. At matching the atom at zero lies outside the interval, and the odd continuous density behaves as $dc/(\pi a^{3/2}A^2\sqrt E)$. Hence
$$
 m_h(I_h)\to \frac{2\arctan 3}{\pi A},\qquad
 m_0(I_h)\sim\frac{6\gamma dc}{\pi a^{3/2}A^2\sqrt\alpha}\,h^2 .
$$
The contrast requires a band that shifts and shrinks with the mismatch. A broad incoherent source need not produce it.

| Reference $h$ | Width of interval | Split maximum | Matched maximum | Time bound |
|---:|---:|---:|---:|---:|
| 0.0025 | $4.3973\times10^{-6}$ | 0.569908 | $5.3708\times10^{-5}$ | $3.2161\times10^5$ |
| 0.00125 | $5.4966\times10^{-7}$ | 0.570019 | $1.3422\times10^{-5}$ | $2.5729\times10^6$ |
| 0.000625 | $6.8707\times10^{-8}$ | 0.570047 | $3.3550\times10^{-6}$ | $2.0583\times10^7$ |

These are probabilities, with time in model units. [The script](focus.py) checks two quadrature rules against each other and recovers the integrated peak mass of the earlier width calculation. Both use the same lattice resolvent. [Full table](focus.csv).

## A cost even for the best pulse

Remove the center phase from the odd amplitude, $b(t)=e^{i\alpha h^2t}\langle D_-,e^{-itH}\psi\rangle$. On the specified band the shifted Hamiltonian has norm at most $\Delta_h$. Therefore
$$
 |b(t)-b(s)|\le \Delta_h |t-s| \sqrt{m_h(I_h)} .
$$
From zero amplitude to half of the optimum **probability** takes at least $1/(\sqrt2\Delta_h)$, the final column of the table. If the starting amplitude is at most $\eta\sqrt{m_h(I_h)}$, replace $1/\sqrt2$ in the numerator by $(1/\sqrt2-\eta)_+$. This bound concerns a change in a band-limited signal. It does not assume a band-limited wave has an exact turn-on time.

The signal can be large and still disappear. In this static system a permanent donor remnant from a free incoming wave would contradict channel orthogonality. The [recoil calculation](scattering.md) adds a separate passing particle. A bound target and an escaping source together belong to the scattering continuum of that larger system. No heating rate or cosmological event follows from these bounds.
