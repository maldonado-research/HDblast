# Can all 160 fermions decay through three lepton flavours?

[Study guide](README.md) · [Code](flavor.py) · [32 cases](flavor.csv)

**At exact degeneracy, at least 157 of the 160 independent flavour combinations have no direct decay through the specified Yukawa interaction.** Giving the fermions slightly different masses can reopen that route. How much splitting is enough depends on the widths and the number of parents sharing each decay channel. We derive an exact mean lifetime in a vacuum model of coherent decay and test the survival probability separately.

## 1. A rank condition on a visible interaction

Let the 160 Dirac fermions be electroweak singlets with the same conserved lepton number. Consider the interaction

$$
 -\sum_{\alpha=1}^{3}\sum_{j=1}^{160}Y_{\alpha j}
 \bar L_\alpha \widetilde H\psi_{Rj} + \text{Hermitian conjugate}.
$$

Here $L_\alpha$ are the lepton doublets and $\widetilde H$ is the conjugate Higgs doublet. For equal Dirac masses, rotate the left and right singlet fields together to put the kernel of $Y$ on the last columns. A common diagonal coupling to the oscillating field also stays diagonal. The rank of $Y$ limits direct decay to at most three independent combinations. The two weak components give the same flavour vector for a given lepton flavour. Antiparticle decays are the conjugate process. Spin does not supply extra independent columns in $Y$.

Assume the initial reduced density matrix in parent flavour is $I/160$. This holds for equal incoherent populations or for a pair with equal amplitudes in matching flavour states after tracing out the partner. Even if all three coupled combinations decay, at least $157/160=98.125\%$ of the initial population remains in the uncoupled subspace under direct decay alone. This fraction also applies to initial energy at fixed momentum for equal masses. The final share of cosmic radiation needs a separate calculation. Massive survivors eventually redshift more slowly than radiation.

At exact degeneracy even a bath correction of the form $Y^\dagger C Y$ vanishes on this kernel for any matrix $C$. Decays, inverse decays or a treatment of spin within this portal alone cannot populate a zero Yukawa column from visible matter. However, scattering through a different interaction, pair annihilation back into the scalar sector, a nonuniversal production coupling or a new mass matrix could change the relic abundance. A sterile single particle being stable under this interaction does not conserve the total number of sterile pairs.

## 2. A split spectrum with three shared channels

As an example, let each column couple to just one lepton flavour. Use three disjoint blocks of $n=54,53,53$ columns. Choose real positive couplings by field rephasing. Within each block space the parent masses evenly over a full fractional spread $\Delta$ around $M_0=0.01m$, where $m$ is the oscillating field mass. Define

$$
 \Gamma_0=\gamma M_0,\qquad
 d_j=\frac{M_j-M_0}{\Gamma_0}
 =\frac{\Delta}{\gamma}\left(\frac{j}{n-1}-\frac12\right),
 \qquad j=0,\ldots,n-1.
$$

This note uses $\Gamma_0$ for the **parent fermion** reference width. The width of the oscillating field is a separate quantity. For massless visible products, one component of the unbroken weak doublet gives spin-averaged matrix element squared $|Y_{\alpha j}|^2 M_j^2/2$ and two-body width $|Y_{\alpha j}|^2 M_j/(32\pi)$. Including both components gives the isolated Dirac particle width $\Gamma_j=|Y_{\alpha j}|^2 M_j/(16\pi)$. The antiparticle has the same width. At rest, integration over all directions gives the same total rate for either spin.

We compare two choices for $r_j=\Gamma_j/\Gamma_0$.

* **Equal fractional widths.** All columns have the same coupling magnitude $\sqrt{16\pi\gamma}$, giving $r_j=1+\gamma d_j$.
* **Equal absolute widths.** Adjust each coupling magnitude to $\sqrt{16\pi\gamma M_0/M_j}$, giving $r_j=1$.

In units of $\tau=\Gamma_0 t$ use the following constant generator for the amplitude in each block, after removing the common rest energy,

$$
 A=-iD-\tfrac12 uu^T,\qquad D=\mathrm{diag}(d_j),\qquad u_j=\sqrt{r_j}.
$$

We assume the same final states are available to the entire block with loss amplitudes $u_j$. The norm then obeys $d\|v\|^2/d\tau=-|u^T v|^2$. This is a memoryless, common-channel approximation with no return flux. We take the Hermitian mass term diagonal in the chosen basis and omit additional dispersive mixing. Whether the physical bath preserves this coherence needs a quantum transport calculation. The split examples assume equal initial populations even when the production kinematics differ.

Write $K=e^{A\tau}$ for each block. With $N=160$ the total surviving fraction is

$$
 S(\tau)=\frac1N\sum_{\rm blocks}\mathrm{tr}(K^\dagger K).
$$

At exact degeneracy each block has one coupled mode with probability decay rate $n$ and $n-1$ stationary modes, giving $S=(157+e^{-54\tau}+2e^{-53\tau})/160$. For distinct masses within each block every eigenvalue $z$ has strictly negative real part. Indeed $-2\mathrm{Re}\, z=|u^T v|^2/\|v\|^2$ for an eigenvector $v$. A zero rate would require an eigenvector of $D$ orthogonal to $u$, impossible with simple spectrum and all $u_j>0$. Thus $S$ eventually vanishes for any positive spread on this grid. Taking the spread to zero before the long-time limit gives a different result from taking the long-time limit first.

**A finite-time lower bound.** The determinant of $K^\dagger K$ over all blocks is $\exp(-\tau\sum_j r_j)=e^{-N\tau}$. The arithmetic mean of its eigenvalues is at least their geometric mean, so $S(\tau)\ge e^{-\tau}$. This also holds with a time-dependent Hermitian mixing term at fixed total width, by the determinant equation for the propagator. It assumes a uniform initial population and evolution by a loss amplitude.

## 3. Exact mean survival time

For distinct masses in one block define the positive matrix

$$
 P=\int_0^\infty K^\dagger K\, d\tau,
 \qquad A^\dagger P+PA=-I.
$$

The second relation follows by differentiating the integrand. The diagonal equations give $(Pu)_j=1/u_j+i q_j$ for real $q_j$. The other components are

$$
 P_{jk}=\frac{q_j u_k-u_j q_k-i(u_j/u_k+u_k/u_j)}{2(d_j-d_k)},\qquad j\ne k.
$$

Taking imaginary and real parts of $Pu$ gives

$$
 q_j=-\sum_{k\ne j}\frac{r_j+r_k}{2u_j(d_j-d_k)},\qquad
 P_{jj}=\frac1{r_j}-\sum_{k\ne j}\mathrm{Re}(P_{jk})\frac{u_k}{u_j}.
$$

In the sum over diagonal entries, each pair contributes $-\mathrm{Re}(P_{jk})(u_k/u_j+u_j/u_k)$. The coefficient multiplying each $q_j$ after collecting the terms is exactly $q_j$. Hence

$$
 \boxed{\Gamma_0\langle t\rangle=\int_0^\infty S(\tau)\,d\tau
 =\frac1N\sum_{\rm blocks}\sum_j\left(\frac1{r_j}+q_j^2\right).}
$$

The first term is the mean under independent decays. The extra lifetime is nonnegative. This formula permits unequal positive widths and arbitrary distinct masses within a block.

For equal absolute widths, $q_j=-h_j$ with $h_j=\sum_{k\ne j}1/(d_j-d_k)$. In $\sum_j h_j^2$ the terms containing three distinct indices cancel because the cyclic sum of $1/[(x-y)(x-z)]$ is zero. Thus

$$
 \Gamma_0\langle t\rangle
 =1+\frac1N\sum_{\rm blocks}\sum_{j\ne k}
 \left(\frac{\Gamma_0}{M_j-M_k}\right)^2.
$$

For equal fractional widths $q_j=-u_j h_j+\gamma(n-1)/(2u_j)$. Symmetry of the grid gives $\sum_j d_j h_j^2=0$ and antisymmetry gives $\sum_j h_j=0$. Writing $R=\Delta/\gamma$, we obtain

$$
 \boxed{\Gamma_0\langle t\rangle
 =\frac1N\sum_{\rm blocks}\left[1+\frac{\gamma^2(n-1)^2}{4}\right]
 \sum_{j=0}^{n-1}\frac1{r_j}+\frac{C}{R^2},}
$$

$$
 C=\frac{2}{N}\sum_{\rm blocks}\sum_{k=1}^{n-1}
 \frac{(n-k)(n-1)^2}{k^2}=8441.930427\ldots .
$$

For equal absolute widths the grid gives $1+C/R^2$. Keeping the **mean** within 1% of the independent value requires $R\ge\sqrt{100C}\simeq918.80$ in that case. This condition alone cannot guarantee accurate individual rates.

**How much can rearranging the masses help?** For any ordered set of distinct offsets within a span $R$, the sum of the $n-k$ gaps $d_{j+k}-d_j$ is at most $kR$ since each adjacent interval is counted at most $k$ times. Convexity of $x^{-2}$ then bounds the sum of their inverse squares below by $(n-k)^3/(kR)^2$. For the same three block sizes and equal absolute widths, replacing $C$ by $2\sum_{\rm blocks}\sum_{k=1}^{n-1}(n-k)^3/(Nk^2)=8059.700478\ldots$ therefore gives a lower bound valid for any spacing. Even the best such arrangement needs $R\ge897.75$ to reach 1% accuracy in the mean. This argument does not optimize over arbitrary Yukawa matrices.

## 4. Finite-time numerical comparison

The table shows equal fractional widths. Time is in reference rest lifetimes. The 99% column refers to the first time that only 1% of the original particles survive.

| $\gamma$ | Full spread $\Delta$ | Independent mean | Coherent mean | Survival at 10 | Time to 99% loss |
|---:|---:|---:|---:|---:|---:|
| 0.0001 | 0 | 1 | infinite | 98.125% | infinite |
| 0.0001 | 0.0001 | 1.000000 | 8442.9304 | 98.0062% | 43924.24 |
| 0.0001 | 0.01 | 1.000009 | 1.844209 | 0.1498% | 6.42834 |
| 0.0001 | 0.1 | 1.000867 | 1.009315 | 0.00479% | 4.62022 |
| 0.000001 | 0.01 | 1.000009 | 1.000093 | 0.00454% | 4.60531 |

At a 1% spread and $\gamma=10^{-6}$ the largest relative difference between sorted pole rates and sorted isolated rates is about 0.01351%. At a 10% spread and $\gamma=10^{-4}$ that difference is about 1.263% despite the close means. Comparing two sorted lists measures the distribution of rates. Eigenvectors need not correspond to individual mass states.

These estimates describe free, initially stationary parents in vacuum. They do not establish a temperature, a visible fraction or a reheating time. For relativistic parents the phase differences, time dilation and spin-dependent interactions in a medium must be evolved together. Thermal masses, inverse decays, scattering, occupation factors and expansion can alter both the amplitudes and the daughter energy. Splitting also changes production and may change the force on the original field. The exercise identifies a consistency condition for using independent population equations.

## 5. Reproduction and columns

Run `python3 -I -B flavor.py` with NumPy 2.3.5 and SciPy 1.17.0. Add `--write` to regenerate [the table](flavor.csv). The script verifies the matrix equation, including an asymmetric test, and compares the analytic integral with the integrated spectral expansion. It retains interference terms between nonorthogonal eigenvectors and checks finite-time propagation against direct matrix exponentiation for $R\le10^4$. For large detuning it extracts each width from the loss quadratic form to avoid subtracting large frequencies. The 99% time uses a bracket from $S(\tau)\le\Gamma_0\langle t\rangle/\tau$ by monotonicity. Numerical comparisons below $10^{-10}$ in the sorted errors are immaterial here.

The first columns identify the width law, $\mu=M_0/m$, $\gamma$, $\Delta$ and $R$. **free_mean** and **mean** are dimensionless lifetimes. **min_width** and **max_width** are the extreme values of $-2\mathrm{Re}\,z$. **max_sorted_error** is the largest absolute relative deviation of sorted rates within a block. **survival_1** and **survival_10** are number fractions. **time_99** refers to 99% loss. The symbol `inf` marks a divergent mean or unattainable threshold.
