# Two parent momenta can share a boson and produce three pairs at one energy

[Study guide](README.md) · [Full particle calculation](overlap.py) · [More modes and the cost of control](capacity.md)

**The one-contact result cannot be added across different parent momenta without checking the daughters.** In the [matched model](bound.md), each of two independent contacts at exactly one energy can fill at most one pair. Here two fixed couplings produce three pairs with certainty at that same zero bandwidth. All free energies and momenta balance. The change is that two fermion families can emit into the same boson modes.

The effect depends on timing. If just the intermediate pulse area is randomized over a full period, the final mean drops below two. This example tests which assumptions matter in a production model. It gives no rate for heating the universe.

## A resonant set of momenta

Use units with $\hbar=c=1$. Let the parent momenta be $\mathbf q_A=7\hat z$, $\mathbf q_B=-7\hat z$ and both masses $28\sqrt3$. Take two common boson modes $b_i$ with $\mathbf k_\pm=\pm24\hat x$. The two families of fermion modes $c_{\alpha i}$ have momenta $\mathbf q_\alpha-\mathbf k_i$, $\alpha=A,B$. For massless daughters each conversion has energies $49=25+24$. A finite periodic box accommodates these momenta.

Prepare two filled fermion donors $a_1,a_2$ at momentum $\mathbf q_A$ with separate labels, and one filled donor $d$ at $\mathbf q_B$. Start the daughters empty. Use two fixed angular combinations
$$
 F_\alpha^\dagger=\sum_{i=\pm}g_{\alpha i}c_{\alpha i}^\dagger b_i^\dagger,\qquad
 g_A=(1,1)/\sqrt2,\qquad g_B=(\sqrt{23},\sqrt2)/5.
$$
A contact with area $\theta$ applies $\exp[-i\theta(F_\alpha^\dagger a+a^\dagger F_\alpha)]$, where $a$ is a donor of family $\alpha$. Every interaction commutes with total free energy and momentum. Pulses of finite width give the exact rotations for nonoverlapping contacts on resonance. The free energy has value 147 along the whole evolution. Switching, timing, selecting modes and supplying the distinct donor labels are external resources.

The weights are compatible with the two selected matrix elements of the [local vertex](expansion.md) at fixed scale factor. For a right-handed parent spinor with unit polarization $\mathbf s$, the squared amplitude at equal $k$ is proportional to $1-\mathbf s\cdot\widehat{\mathbf q_\alpha-\mathbf k_i}$. Choose $\mathbf s_A=\hat z$ and $\mathbf s_B=(7/8,\sqrt{15}/8,0)$. The latter gives factors $1\pm21/25$ and normalized weights $23/25,2/25$. A positive-energy massive spinor can realize any right-handed spin direction, since its other chiral component is determined by the free Dirac equation with nonzero mass. The second direction uses a helicity superposition. Rephase the distinct fermion modes to make the couplings real.

**Truncation matters.** A local vertex by itself does not select only these two outgoing momenta, suppress all other processes or provide two identical, independently switchable copies of the first donor. The example assumes this selection. There is no independent scattering of daughters. In particular the invariant is now $n_{b_i}=n_{Ai}+n_{Bi}$, so a boson occupation of two is accessible. The canonical matched-pair reduction no longer applies to the combined system.

## Four pulses

1. **Emit the first A pair.** Apply area $\pi/2$ to $a_1$. Up to a common phase this creates $(|+\rangle+|-\rangle)/\sqrt2$, where $|i\rangle$ denotes an A pair at label $i$.
2. **Return the B donor.** Use $d$ with area $5\pi/\sqrt3$. For a fixed A label $i$, creating the boson on the occupied label multiplies the matrix element by $\sqrt2$. Thus the normalized two-state rotation frequency is $r_i=\sqrt{1+|g_{Bi}|^2}$. The two angles are $4\pi$ and $3\pi$. The B donor returns occupied in each case, leaving $(|+\rangle-|-\rangle)/\sqrt2$. Intermediate conversion and its inverse are essential.
3. **Emit the second A pair.** Apply area $\pi/2$ to $a_2$. With no B daughter present, the two A composites are canonical fermions again. Their original equal combination is vacant. This pulse fills it, leaving both A labels occupied.
4. **Convert the B donor.** Each boson label is now occupied once, so $r=\sqrt2$. An area $\pi/(2\sqrt2)$ converts $d$ completely. The final state contains three fermions and three bosons.

The phase returned by step 2 can move the A pair into an orthogonal combination even though the two A energies are equal. With no shared constituents this operation cannot change the A state.

## Timing test and an exact probability

Replace the second pulse area by $5t/\sqrt3$. Keep all other areas fixed. Then
$$
 \Pr(m=3)=\frac14(\cos 4t-\cos 3t)^2 .
$$
To see this, keep the two paths that enter pulse 3 with the B donor occupied. The cosine factors multiply the two A amplitudes. The opposite fermion signs on filling the missing A label select their difference divided by two. Pulse 4 converts that component with certainty.

Could an earlier B conversion also give three pairs? Fix its label $j$. For the A pair initially at $i$ and the remaining A label $k\ne i$, the stimulation factors in pulses 2 and 3 have product
$$
 \sqrt{1+\delta_{ij}}\sqrt{1+\delta_{kj}}=\sqrt2.
$$
The second A pulse has frequency $\sqrt{3/2}$ for either $j$. The remaining coefficients depend on $i$ alone apart from $g_{Bj}$. The A and B conversion operators contain even fermion products on distinct fermions, so moving the B bilinear past the A bilinear adds no relative sign. Consequently the component already holding all three pairs just before pulse 4 points along the B combination that couples to $d$. Pulse 4 removes it completely. Components with fewer than two A pairs cannot reach three.

| Second pulse | Final mean pairs | Probability of three |
|---|---:|---:|
| Tuned, $t=\pi$ | 3 | 1 |
| 1% short | 2.986106 | 0.987715 |
| 1% long | 2.986026 | 0.987715 |
| 5% short | 2.691342 | 0.722520 |
| 5% long | 2.682486 | 0.722520 |
| Uniform $t$ over $[0,2\pi]$ | 1.974443 | 0.25 |
| Equal B weights at original area | 1.009732 | 0 |
| Equal B weights at a common $4\pi$ return | 1.956362 | 0 |

A uniform phase average gives $1/4$ for the three-pair event by orthogonality of the two cosines. This is uncertainty in one pulse area. It differs from continuous decoherence or drawing all interactions from a thermal bath. The equal-weight rows change the B coupling and use respectively $5\pi/\sqrt3$ and $4\pi/\sqrt{3/2}$ for the second pulse.

## Verification and related work

Run **python3 -I -B overlap.py** with NumPy. It builds seven elementary fermion operators with parity signs, two boson ladders through occupation three and all conversion terms before restricting to the 18 states with the conserved numbers and energy among 2,048 basis states. The accessible boson levels stop at two. It checks the anticommutators, vanishing leakage, the intermediate B excitation and return, and the final probability against direct matrix evolution at 128 phases. The amplitudes after the variable pulse have only harmonics 3 and 4 and all later operations are fixed. The grid therefore integrates the quadratic observables exactly up to floating-point error.

Occupation-dependent rotations and number-selective phases are familiar in quantum optics. [Heeres et al.](https://arxiv.org/abs/1503.01496) use a dispersively coupled qubit to imprint phases on oscillator states. [Huang et al.](https://arxiv.org/abs/2605.18658) study control with Jaynes–Cummings interactions. [Gavrilik and Mishchenko](https://arxiv.org/abs/1912.11021) analyze when boson–fermion composites realize fermion algebra. These precedents motivate checking the exact algebra here. None supplies evidence for this cosmological preparation.
