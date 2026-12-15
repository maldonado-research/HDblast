# Two sites joined by a single hopping bond

[Study](README.md) · [Sparse calculation](dimer.py)

The dimer tests whether a nonzero hopping term actually moves fermions when its **mean energy is zero**. At the end of the pulse, some sites have lost or gained a fermion of a given flavor. The effects of scattering still have opposite signs for the two choices of memory coupling.

## Model

Use two sites, each with donor fermions $a_i$, hard-core bosons $b_i$, fermions $c_i,d_i$ and one shared two-state memory for the two flavors $i=1,2$. Initially both donors at each site are occupied, the daughter modes are empty, and the two memories are independently maximally mixed. All energies use the unit daughter rest energy. The free Hamiltonian is always present,

$$
H_{\rm free}=2N_a+N_b+N_c+N_d+JK,\qquad
K=\sum_i (c_{0i}^\dagger c_{1i}+c_{1i}^\dagger c_{0i}).
$$

Each direction of this single bond appears once. Summing periodic forward bonds over a length-two ring and including their adjoints would double $J$.

During a square pulse of duration $T=9.7$ add the interaction $V$, summed over sites with the following local terms and their adjoints,

$$
\sum_i b_i^\dagger c_i^\dagger a_i\otimes U_i+
\ell d_1^\dagger d_2^\dagger c_2 c_1\otimes I,
\qquad
U_1=\frac{\sigma_z+\sigma_x}{\sqrt2},\quad
U_2=\frac{\sigma_z+\cos\phi\,\sigma_x+\sin\phi\,\sigma_y}{\sqrt2}.
$$

Here $s=(1+\cos\phi)/2$ is $3/4$ for A and $1/4$ for B, with $\sin\phi\ge0$. Scattering off and on mean $\ell=0$ and $1$.

## Energy and transport checks

Each local $n_{a_i}+n_{b_i}=1$. Even an ordinary boson initially empty remains at occupancy zero or one by this conservation law. There are two fermions of each flavor across the dimer, and $d_1,d_2$ always occur together locally. Thus $N_b=N_c+N_d=4-N_a$ and rest energy is exactly 8. At switch-off the daughter energy and donor energy loss, both divided by initial energy 8, satisfy

$$
F_{\rm out}=\frac{\langle N_b\rangle}{4}+\frac{J\langle K\rangle}{8},
\qquad F_{\rm lost}=\frac{\langle N_b\rangle}{4}.
$$

Their difference also equals mean switching work divided by 8, computed independently from $(\langle V\rangle_{0}-\langle V\rangle_{T})/8$. The calculation checks both expressions. A memory basis exists in which the two Pauli vectors lie in the real $xz$ plane. In that basis the parity $(-1)^{N_b+N_{d_1}+N_{\rm odd}}$ reverses every interaction and hopping term, with $N_{\rm odd}$ the number of fermions at site 1. Combining this parity with complex conjugation leaves the initial density matrix and its evolution invariant after removing the constant rest energy. Hence $\langle K\rangle=\langle V\rangle=0$ throughout. Separately, $(-1)^{N_{\rm odd}}$ exchanges $J$ with $-J$ while preserving the measured occupations.

As a witness of motion define $P_{\rm move}$ as the probability, at $T$, that for at least one flavor site 0 no longer has exactly one fermion of that flavor, counting $a,c,d$ together. This is a probability for one specified site. In the dimer, conservation of each global flavor count implies the same event at site 1, so the probability for either site equals the tabulated value. Larger chains need not have this property. Only the hopping term can change this count. A round trip can leave no signal in this observable.

## Results

These are final values at one duration. The gain is the difference of $F_{\rm out}$ with scattering on minus off.

| Memory | $\lvert J\rvert$ | $F_{\rm out}$ off | $F_{\rm out}$ on | Gain | $P_{\rm move}$ off | $P_{\rm move}$ on |
|:--|--:|--:|--:|--:|--:|--:|
| A | 0 | .17991255 | .75921466 | +.57930211 | 0 | 0 |
| A | .01 | .17997654 | .75907803 | +.57910149 | .00060219 | .00037920 |
| A | .02 | .18016715 | .75866748 | +.57850032 | .00238472 | .00151343 |
| B | 0 | .86048056 | .27462752 | −.58585304 | 0 | 0 |
| B | .01 | .86009639 | .27517644 | −.58491995 | .00154104 | .00152491 |
| B | .02 | .85894523 | .27681516 | −.58213007 | .00612144 | .00607411 |

Run `python3 -I -B dimer.py` with NumPy and SciPy. Enumerating twelve fermion bits subject to the conserved counts gives $6^2+2\cdot4^2+1=69$ occupations according to whether zero, one or both sites have a $d$ pair. The boson bits are determined by the donor bits. Each fermion operation contributes the parity of occupied lower modes in site, species, flavor order. The 276-dimensional matrix includes both memories. Four pure initial columns are propagated with the sparse exponential action and their probabilities averaged. A dense eigensystem checks the amplitudes at $J=0.01$.

At $J=0$ the code checks against the local two-amplitude solution. With

$$
M=\begin{pmatrix}2&2s\\2s&2+\ell^2\end{pmatrix},
\qquad (z_0,z_2)^{\mathsf T}=\cos(T\sqrt{M})(1,0)^{\mathsf T},
$$

the local daughter fraction is $(1-z_0^2+z_2^2+\ell^2[\int_0^T z_2(t)dt]^2)/2$. Tests include both signs of nonzero $J$, normalization and energy balance with absolute tolerance $3\times10^{-12}$. These floating-point checks concern the two-site model. Larger volumes and other observation times require separate arguments.
