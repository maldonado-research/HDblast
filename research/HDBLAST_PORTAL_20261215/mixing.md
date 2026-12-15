# Can flavour mixing prevent eventual decay?

[Study guide](README.md) · [Vacuum calculation](flavor.md) · [Energy estimates](theorem.md) · [12 checks](mixing.csv) · [Replay](mixing.py)

**In a particular matrix model, every strictly positive mass spread on the chosen grids restores eventual transfer.** The time needed can become arbitrarily long as the spread tends to zero. Exactly zero spread has protected states. The independent-species simulations cannot determine the duration of heating for a coherent multiplet.

This section gives a sufficient condition for the late limit. It keeps the momentum dependence of the relative oscillation frequencies. It uses a common mass in the kinetic energy and collision rates and neglects finite-temperature shifts of the oscillation Hamiltonian. It is a model of nearly degenerate states, with no estimate of the error of that approximation. It does not solve the flavour evolution during the earlier field crossings.

## 1. A matrix occupation with an equilibrium fixed point

Use the [energy notation](theorem.md), with $M$ the reference parent mass, $\Gamma_\psi=\eta M$, $E=\sqrt{M^2+p^2}$ and $n=\ln a$. Each of the three blocks of size $b=54,53,53$ has the [fractional width prescription](flavor.md), $r_j=M_j/M=1+\Delta(j/(b-1)-1/2)$, $0<\Delta<2$, $u_j=\sqrt{r_j}$, $J=uu^\dagger$. Thus $\mathrm{tr}\,J=b$. Assume the same matrix $0\le F\le I$ per spin and charge sector, up to conjugations of basis. Replace $N f$ in the scalar occupation integrals by the sum of the traces over the blocks.

Define $w=p^2/(p^2+M^2)$ and let $D_w$ be diagonal with

$$
 d_j(w)=\frac{E(\sqrt{p^2+M_j^2}-E)}{\Gamma_\psi M}
       =\frac{r_j^2-1}{\eta(1+\sqrt{w+(1-w)r_j^2})}.
$$

Between passages let the block obey

$$
 F'=\frac{\Gamma_\psi M}{H E}
 \left(A_K F+F A_K^\dagger +K f_{\rm eq}J\right),\qquad
 A_K=-iD_w-\tfrac12 KJ .
$$

Here $K$ and $f_{\rm eq}$ use the common kinetic mass and the [thermal collision law](theorem.md). The actual phase difference per unit time is the difference of the two mass eigenstate energies. At fixed momentum and temperature $f_{\rm eq} I$ is stationary. The equation for $I-F$ has the same form with source $K(1-f_{\rm eq})J$. Variation of constants therefore preserves both matrix inequalities even if the bath changes. The trace of the loss is nonnegative. The trace of the gain agrees with the scalar estimate because $\mathrm{tr}\,J=b$.

At a shell use the specified map $F^+=(1-s)F^-+s(I-F^-)$ with $s=1-e^{-\tau}$. It preserves the occupation interval. This is an assumption on the two-point functions without incoming pair coherence. Its trace gives the signed law in the previous proof. For separate particle and antiparticle matrices one may replace the second term by $s(I-(\bar F^-)^T)$, where the superscript means the transpose of the incoming antiparticle matrix. Use the corresponding particle transpose in the antiparticle equation. The summed trace has the same law and each weighted gain is still bounded by $s\,\mathrm{tr}\,B$. Use the same shell energy and pressureless field and give the opposite collision energy to the bath. Assume a global nonnegative expanding solution with these energy transfers. The mass differences enter the phases and the width vector. We omit their effect on the common stress and the production kinematics. A fully energy-resolved flavour calculation would require new collision and production operators.

## 2. Uniform control over all momenta

The gas loss can vanish at an instant even when the gas is dense, since $J$ has rank one. Instead of counting the instantaneous loss, use the positive lifetime matrix $P(w)$ of [the vacuum calculation](flavor.md) with offsets $d_j(w)$. For $A_1=-iD_w-J/2$ it solves

$$
 A_1^\dagger P+PA_1=-I .
$$

The gaps stay distinct including at $w=1$. The matrix and its first derivative are bounded on this compact interval. The replay uses explicit bounds given below.

At a sufficiently cold cut put $z=T_*/M\le0.001$, using the upper temperature from [the energy estimate](theorem.md). Both collision prescriptions obey

$$
 k_-=\sqrt{(1-.36z^2)(1-.04z^2)}(1-.12z^2)
       [1-2z/(1-.12z^2)]\le K\le 1+2z=k_+ .
$$

Indeed each distribution is bounded by $T/E_d$ for daughter energy $E_d$. An isotropic rest-frame daughter with speed $v_*$ and energy $E_*$ has angular average of its reciprocal lab energy equal to $\mathrm{atanh}(v v_*)/(\gamma v v_* E_*)$, where $v$ and $\gamma$ are the parent speed and Lorentz factor. This is at most $1/E_*$ by monotonicity and $\mathrm{atanh}(v)\le v\gamma$. The two rest energies are bounded below by $M(1-.12z^2)/2$ and $M/2$ for the fermion and boson respectively.

Take $L\ge\sup_w\|\partial_wP\|$, using the spectral norm, and set

$$
 c\ge\frac{\max(1-k_-,k_+-1)^2}{2k_-}\sup_w\|Pu\|^2,\qquad
 B(w)=P(w)+(c+Lw)I .
$$

Since $w'=-2w(1-w)$ at fixed comoving momentum, $B'\preceq0$. For a test vector $x$, the change in the vacuum dissipation form from $K-1$ is bounded above by $|K-1|\|Pu\|\|x\||u^\dagger x|$. Completing the square against $-cK|u^\dagger x|^2$ proves

$$
 A_K^\dagger B+BA_K\preceq-\tfrac12 I .
$$

Thus this weighted occupation must decay in the absence of sources even though the ordinary trace has no pointwise strictly positive loss rate.

## 3. Returning to the expansion and inverse reactions

Let $U$ bound $\|B\|$ over all blocks. In comoving units define $Z$ just like the gas energy $D$ with each $\mathrm{tr}\,F$ replaced by $\mathrm{tr}(BF)$. Write $A$ for the comoving gas trace energy, $G$ for the inverse gain and $Q_0=a^4 b_*s$ for the empty-shell injection. The matrix estimates give

$$
 Z'\le [U-c_p] A+U(G+Q_0),\qquad c_p=\Gamma_\psi/(2H_c).
$$

Here the derivative of each comoving particle energy contributes at most $U A$, while the damping has the factor $M/E\ge(M/E)^2$. Each shell jump in weighted occupation is at most $s\,\mathrm{tr}\,B$. The incoming energy argument of [section 3](theorem.md) still holds for the trace, since the unweighted collision loss is nonnegative. It yields

$$
 \int Q_0\,dn \le S_c+J_S+2(D_c+G_*)/\kappa .
$$

Choose the cut late enough that $c_p>U$. Integrating bounds the trace energy and hence the final increase of the nonhidden comoving budget,

$$
 \boxed{0\le Y_\infty-Y_c\le J_S+
 \frac{U}{c_p-U}\left[S_c+J_S+(1+2/\kappa)(D_c+G_*)\right].}
$$

In particular $\int A\,dn$ is finite. The limit and momentum-tail argument of [section 4](theorem.md) uses only integrability of this trace, bounded total positive inputs and conservation of comoving momentum between events. It therefore gives $D\to0$, $S\to0$ and $V\to Y_\infty$. This holds for each fixed nonzero spread. The required cut need not be uniform as $\Delta\to0$.

## 4. Bounds used in the replay

Let $l=1-\Delta/2$, $h=[(1+\Delta/2)^2-1]/(2l^2)$ and $R_{jk}=\eta/(l|r_j-r_k|)$ off diagonal, zero on the diagonal. Indeed

$$
 d_j-d_k=\eta^{-1}\int_{r_k}^{r_j}\frac{r\,dr}{\sqrt{w+(1-w)r^2}} .
$$

The integrand is at least $l$ and its absolute logarithmic derivative in $w$ is at most $h$. The inverse gap is bounded by $R_{jk}$ and its derivative by $hR_{jk}$. In the [explicit metric](flavor.md) bound $|q_j|$ by $H_j$ and $|P_{jk}|$ off diagonal by $T_{jk}$, with

$$
 H_j=\sum_{k\ne j}\frac{(r_j+r_k)R_{jk}}{2u_j},\qquad
 T_{jk}=\frac{R_{jk}}2(H_j u_k+u_j H_k+u_j/u_k+u_k/u_j).
$$

The derivative of each off-diagonal entry is bounded by $2hT_{jk}$ by the product rule. With $R_j=\sum_{k\ne j}T_{jk}(1+u_k/u_j)$, the diagonal formula and row sums give

$$
 \|P\|\le\max_j(1/r_j+R_j),\quad
 L=2h\max_j R_j,\quad
 \|Pu\|^2\le\sum_j(1/r_j+H_j^2).
$$

Use the sum of the block's norm bound, $c$ and $L$ for that block, then maximize over blocks. The row bounds apply on the entire interval. [mixing.py](mixing.py) also tests the dissipation matrix, metric derivative and norm bounds at nine momentum parameters for each block size.

For a numerical example set $T_*=0.001 M$ where $M=0.01m$ and $m=1.2431333164088\times10^{12}$ GeV. This cut uses the energy of the whole nonhidden sector expressed as a temperature. The actual bath can be cooler. Take $W/Y_c\le0.067454/B_\nu$ and use the corresponding upper bound on $H_c$ and $W=0$ for its lower bound at that fixed $Y_c$. The inverse gain estimate gives $G_*/Y_c<10^{-200}$. Use $S_c+D_c\le Y_c$ and $J_S/Y_c\le2(1+G_*/Y_c)/[\kappa(c_s-1)]$. In all [12 comparisons](mixing.csv) the remaining **growth of total comoving nonhidden energy** is below 0.112% of its cut value. This does not say what fraction has already reached the bath at the cut. The hidden-radiation assumption comes from the [conditional matching calculation](match.md). The column **W_bound** denotes the matrix bound $U$. The CSV gives the blockwise bounds, $c_p$, and the bounds on $J_S/Y_c$ and $(Y_\infty-Y_c)/Y_c$. The numerical figures are rounded evaluations without interval certification.
