# What can the decay products reveal about the parent?

[Study guide](README.md) · [Checks](unitarity.py) · [Parent lifetimes](../HDBLAST_PORTAL_20261215/flavor.md) · [Rotating decay channels](../HDBLAST_MIXING_BOUND_20261215/rotation.md)

**A single instantaneous decay channel can emit perfectly distinguishable states.** The distinction can be stored in phases across time even when two time distributions coincide and the energy spectra overlap. The rank of the complete output therefore need not equal the rank of the instantaneous loss matrix.

There is also a consistency check for proposed emission waveforms. On a grid of 54 parents with neighbouring frequencies almost 189 isolated widths apart, every two-parent check permits a particular set of truncated exponential emissions. Taken together, those emissions would assign probability above one to a coherent input. The failure concerns the proposed amplitudes. The mean decay time in a consistent common-channel model is still within 0.01% of the independent estimate on this grid.

## 1. Conservation of inner products

Start with $n$ orthogonal parent states and the same empty environment. At time $T$ write $K_T$ for their surviving amplitudes and $E_T$ for their complete emitted states, in orthogonal sectors. Include any unobserved records in these sectors. With additional sectors one can group all alternatives to emission into $K_T$. Unitarity gives

$$
 G_T=E_T^\dagger E_T=I-K_T^\dagger K_T .
$$

Thus a proposed emission map admits **some** completion at that time precisely when $G_T\preceq I$, given enough space for the complement. Necessity follows by taking norms. Sufficiency follows by choosing $K_T=(I-G_T)^{1/2}$ and extending the orthonormal columns to a unitary on an enlarged space. This construction supplies no Hamiltonian for a whole history. If the survival amplitudes are prescribed, the full identity must hold.

For two labels with emission probabilities $p_i,p_j$, positivity of the complementary Gram matrix gives

$$
 |(G_T)_{ij}|^2\le(1-p_i)(1-p_j).
$$

If the surviving states are required to remain orthogonal, the emitted vectors must already be orthogonal. Once all parents decay, the full outputs are orthonormal. Tracing out a record or measuring only energy can conceal their distinguishability. These are statements about pure columns of a unitary evolution with a common initial environment. They do not constrain a classical fit of line intensities alone.

### A bounded microscopic example

Take a single-excitation Hamiltonian on $\mathbb C^n\oplus L^2([-W,W],d\omega)$,

$$
 H=\begin{pmatrix}D&B^\dagger\\ B&\omega\end{pmatrix},
 \qquad D=\operatorname{diag}(d_j),\qquad
 (Ba)(\omega)=g(\omega)La ,
$$

where $L$ is one row, $g$ is square integrable and $\omega$ denotes multiplication by detuning. This bounded self-adjoint model conserves the inner products exactly. Integrating the second component with empty initial continuum gives

$$
 (E_T a)(\omega)=-i g(\omega)\int_0^T e^{-i\omega(T-t)}L K_t a\,dt .
$$

All output waveforms use the same coupled parent propagator. Substitution into the first component gives a memory term proportional to $L^\dagger L$ with kernel $\int |g(\omega)|^2 e^{-i\omega(t-s)}d\omega$. Return amplitudes are possible. This model does not assume complete decay or exact exponential lifetimes.

## 2. Independent exponential pulses can fail collectively

In isolated lifetime units, propose one common output stream with columns

$$
 f_j(t)=e^{-t/2-id_j t},\qquad 0<t<T.
$$

At infinite duration these have Lorentzian spectral intensities in detuning. Assume no extra record distinguishes the labels. Put $s=e^{-T}$, $p=1-s$, $U_{jj}=e^{-id_jT}$. Integrating the pulses gives

$$
 C_{jk}=\frac1{1+i(d_k-d_j)},\qquad G_T=C-sU^\dagger C U.
$$

Even if survivor amplitudes may mix arbitrarily, testing on a top eigenvector of $C$ requires

$$
 \boxed{p\,\lambda_{\max}(C)\le\lambda_{\max}(G_T)\le1 .}
$$

At $T\to\infty$ any nonzero off-diagonal entry already breaks the condition since $\operatorname{tr}C=n$. Positive semidefiniteness of $C$ alone is insufficient. A separate record attached to each emission would change the Gram matrix.

Use the [equal absolute width grid](../HDBLAST_PORTAL_20261215/flavor.md) in the 54-member block with span $R=10^4$, spacing $b=R/53$, $d_j=b(j-53/2)$, $j=0,\ldots,53$. At $T=\log100$ one has $p=0.99$. Every pair passes the two-label completion test since

$$
 |(G_T)_{jk}|\le\frac{1+s}{\sqrt{1+b^2}}<s\qquad(j\ne k).
$$

But the trial vector $a_j=z^j/\sqrt{54}$, $z=(99+20i)/101$, has unit norm and

$$
 a^\dagger C a=1+\frac2{54}\sum_{k=1}^{53}(54-k)
 \operatorname{Re}\frac{z^k}{1+ikb}>1.0147678 .
$$

The [program](unitarity.py) checks the rational sum exactly. Consequently $p$ must be below $0.98545$ for this family of pulses. At the proposed 99% the largest emission probability exceeds $1.00462$. Any admissible replacement of $E_T$ must differ in operator norm by more than $0.00230$, by the reverse triangle inequality. **This cap applies only to the independent waveforms.** It sets no upper bound on conversion with other waveforms.

## 3. Common dynamics produces different shapes

For comparison, use the [memoryless vacuum model](../HDBLAST_PORTAL_20261215/flavor.md) with $L=(1,\ldots,1)$,

$$
 A=-iD-\tfrac12L^\dagger L,\qquad K_t=e^{At},\qquad (E_Ta)(t)=LK_ta,\quad 0<t<T .
$$

Differentiating $K_t^\dagger K_t$ gives $-K_t^\dagger L^\dagger L K_t$. Integration proves the required Gram identity. This model even has mutually consistent unitary evolutions on successive intervals. For a possibly nonempty incoming waveform $\xi\in L^2(0,T)$, set

$$
 a'=Aa-L^\dagger\xi,\qquad \zeta=\xi+La .
$$

Then $d\|a\|^2/dt=|\xi|^2-|\zeta|^2$, so $(a(0),\xi)\mapsto(a(T),\zeta)$ is an isometry. Given any final state and outgoing waveform, solve $a'=-A^\dagger a-L^\dagger\zeta$ backwards and recover $\xi=\zeta-La$. Thus the isometry is onto. The empty input recovers the emission model above. We make no claim that a bounded band gives this Markov law exactly.

For distinct frequencies, $E_T^\dagger E_T$ has rank $n$ for **every** $T>0$. A null vector would give $LK_ta=0$ throughout the interval, so $K_ta=e^{-iDt}a$ there. Linear independence of the exponentials then forces $a=0$. A purely imaginary eigenvalue of $A$ would likewise require an eigenvector of $D$ in the kernel of $L$, impossible here. Since $A+A^\dagger\preceq0$, all modes decay and the infinite-time output Gram is $I$. At equal frequencies, every vector in the kernel of $L$ survives and the emitted Gram has rank one. Full rank at positive splitting need not imply useful distinguishability on a short interval.

On the 54-label grid at $T=\log100$, the common model gives mean emission $0.98999893$ for equal populations. Its mean lifetime is $1.00008662$ by the inverse-gap sum in the [lifetime derivation](../HDBLAST_PORTAL_20261215/flavor.md). A close estimate of the population average can coexist with an inconsistent assignment of individual amplitudes.

## 4. Two parents, three measurements

Set $d_1=-1/2$, $d_2=1/2$. Since $(A+I/2)^2=0$, the exact emitted amplitudes are

$$
 f_{1,2}(t)=e^{-t/2}\left[1+(-1\pm i)t/2\right].
$$

They have equal time intensities. Through $T$ both emit with probability $p=1-e^{-T}(1+T^2/2)$ and the emitted overlap is $c=e^{-T}(T-iT^2/2)$. With equal priors and conditional on emission, the optimal coherent measurement succeeds with probability $(1+\sqrt{1-|c/p|^2})/2$. Indeed the difference of the normalized pure-state projectors has eigenvalues $\pm\sqrt{1-|c/p|^2}$ on their span, and projection onto its positive eigenspace maximizes the difference in outcome probabilities. At $T=\log100$ the conditional success is about $0.99571$, with emission probability $0.88396$.

For the complete emission, take the Fourier transform with $e^{i\omega t}$. The two spectral densities are

$$
 p_{1,2}(\omega)=\frac{(\omega\mp1/2)^2}{2\pi(\omega^2+1/4)^2},
 \qquad -\infty<\omega<\infty .
$$

The preferable label changes at zero. Integrating $|p_1-p_2|/2$ gives total variation $2/\pi$, using $\int_0^\infty\omega\,d\omega/(\omega^2+1/4)^2=2$. The best single-event success probabilities for equal priors are

| Retained information | Success |
|---|---:|
| Emission time alone | $1/2$ |
| Frequency alone | $1/2+1/\pi\approx0.81831$ |
| Complete coherent mode | $1$ |

These are idealized measurements in a model with unbounded detunings. Passive readout of the completed output cannot alter past survival. Using the accumulated output Gram as an instantaneous decay matrix would count evolution within the measurement interval as an extra interaction. Testing the [cosmological projection assumption](../HDBLAST_MIXING_BOUND_20261215/rotation.md) instead requires a microscopic derivation of the coupling, bath memory and any additional records produced during decay.

## Reproduction

Run **python3 -I -B unitarity.py** with Python 3.12, NumPy and SciPy. Besides the exact rational test, the program checks time and frequency integrals against matrix propagation. For the bounded example it uses $W=6$, $g=1/\sqrt{2\pi}$, $L=(1,0.9,1.1)$, $D=\operatorname{diag}(-0.5,0.1,0.7)$ and $T=3.2$. It compares full Hamiltonian propagation with the history integral, then compares 48 and 72 Gauss nodes in frequency. These numerical consistency checks do not certify a physical bandwidth or establish that the cosmological system follows either example.
