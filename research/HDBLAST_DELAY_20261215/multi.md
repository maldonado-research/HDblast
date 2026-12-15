# Several contacts in a finite frequency band

[Study guide](README.md) · [Numerical check](multi.py)

Suppose the contact with a selected finite-dimensional band always lies in a fixed subspace of dimension $r$ in the Schrödinger picture. The band can contain many more than $r$ modes. A single contact has $P=uu^\dagger$. In general $P$ projects onto the contact subspace, $Q=I-P$, and $\Omega$ is the fixed free Hamiltonian in the band. Frequencies are angular frequencies. Let $W$ be the spectral width, $T$ the duration and $x=WT/(2\pi)$.

Write $X=C/f$ for the normalized covariance. In this note $A(t)=X_{\rm band}(t)$ denotes its compression to the selected band and $S=\operatorname{Tr}A(T)$. Assume

$$
 A(0)=0,\qquad 0\le A(t)\le I,\qquad
 Q\big(\dot A+i[\Omega,A]\big)Q=0.
$$

These hypotheses follow from initially empty band modes, passive dynamics with normalized full covariance between zero and the identity, and couplings to the rest confined to $P$. Arbitrary donor control is allowed. A finite number of instantaneous contacts preserving $QAQ$ is also allowed. Between jumps take $A$ absolutely continuous. The assumptions exclude an independently driven coupling straight into the complement $Q$.

## Bound

Let $\rho=\operatorname{rank}(Q\Omega P)\le r$. For any positive integers $m,J$ define

$$
 N=\lceil x/2\rceil,\qquad
 \epsilon^2=3^{-2m}+\frac{4}{\pi^2 2^J}.
$$

Then

$$
 S\le r+\rho\big(2N+1+2mJ+\pi x\epsilon\big).
$$

The band dimension and the available initial occupation give separate caps. Choosing $m=\max(1,\lceil\log_3(1+x)\rceil)$ and $J=\max(1,\lceil2\log_2(1+x)\rceil)$ gives

$$
 S\le r+\rho x+O\!\left(\rho[1+\log^2(1+x)]\right).
$$

The coefficient of $rx$ when $\rho=r$ is attainable asymptotically. Use $r$ orthogonal copies of a band with $K\ge2$ equally spaced frequencies spanning $W>0$, each with a flat contact. In each copy the freely rotated contact vectors at $K$ successive times spaced by $2\pi(K-1)/(KW)$ form a Fourier basis up to phases. Swap in one independent donor per contact at each time. The final normalized mean is $rK$ and $x=(K-1)^2/K$ between first and last swap. For bounded pulses one can take the pulse durations to zero for each fixed $K$ before increasing $K$. This is a supremum construction with no fixed common strength cap. The upper bound itself requires no decomposition into independent copies.

## Why a time approximation suffices even for strong driving

Center $\Omega$ by a scalar shift so $\|\Omega\|\le W/2$. Work on the orthogonal complement of the contact. Write $H=Q\Omega Q|_Q$, $V=Q\Omega P$ and $D=QAQ|_Q$. Both $\|H\|$ and $\|V\|$ are at most $W/2$. The assumed evolution implies

$$
 \dot D=-i[H,D]-i(VPAQ-QAPV^\dagger).
$$

If $\rho=0$, then $D$ stays empty and $S\le r$. Take $\rho,T>0$ below. Let $R$ project onto the support of $V^\dagger V$, so $V=VR$ and $R\le P$. Since $A^2\le A$,

$$
 PAQAP\le PAP-(PAP)^2\le P/4,\qquad
 \|RAQ\|_{\rm HS}\le\sqrt{\rho}/2 .
$$

Here HS denotes the Hilbert–Schmidt norm. Seek a time-independent projection $L\le Q$ with

$$
 \frac1T\int_0^T\|(Q-L)e^{-iHs}V\|_{\rm HS}^2\,ds
 \le\epsilon^2\|V\|_{\rm HS}^2 .
$$

Propagate the omitted projection backwards as $Z(t)=e^{iH(T-t)}(Q-L)e^{-iH(T-t)}$. The commutator terms cancel when differentiating $\operatorname{Tr}(ZD)$. The traced quantity is continuous at each allowed jump. Between jumps,

$$
 \left|\frac{d}{dt}\operatorname{Tr}(ZD)\right|
 \le 2\|ZV\|_{\rm HS}\|RAQ\|_{\rm HS}
 \le\sqrt{\rho}\,\|(Q-L)e^{-iH(T-t)}V\|_{\rm HS}.
$$

Cauchy–Schwarz in time, $D(0)=0$ and $\|V\|_{\rm HS}\le\sqrt{\rho}W/2$ now give

$$
 \operatorname{Tr}((Q-L)D(T))\le \rho WT\epsilon/2.
$$

The contribution from $P+L$ is at most its rank. The argument uses no bound on the strength or variation of the donor control.

## A common time approximation for all columns of the coupling

Put $B=-TH/(2\pi)$, with spectrum in $[-x/2,x/2]$. For normalized time $y=s/T\in[0,1]$, the coefficient of $e^{2\pi i k y}$ in $e^{2\pi i b y}$ is

$$
 a_k(b)=\frac{c(b)}{k-b},\qquad c(b)=\frac{1-e^{2\pi i b}}{2\pi i},
$$

using the continuous value 1 at $b=k$. Include in $L$ the ranges of $a_k(B)V$ for $|k|\le N$.

For each sign and $j=0,\ldots,J-1$, group frequencies with $2^j\le |k|-N<2^{j+1}$. Set $h=\operatorname{sign}(k)(N+3\cdot2^j/2)$. Add the ranges of

$$
 c(B)(hI-B)^{-l}V,\qquad 1\le l\le m.
$$

The truncated geometric expansion

$$
 \widetilde a_k(b)=c(b)\sum_{l=1}^m\frac{(h-k)^{l-1}}{(h-b)^l}
$$

satisfies $|a_k-\widetilde a_k|\le3^{-m}|a_k|$ because $|h-k|/|h-b|\le1/3$. Each block of columns has rank at most $\rho$, so the total rank is at most $\rho(2N+1+2mJ)$.

For the remaining frequencies take zero as approximant. Since $|c(b)|\le1/\pi$, their total squared coefficient mass is at most

$$
 \frac{2}{\pi^2}\sum_{d=2^J}^\infty d^{-2}\le\frac{4}{\pi^2 2^J}.
$$

On the retained groups the squared error sums to at most $3^{-2m}$ by Parseval. These bounds hold at every spectral point $b$. Applying the spectral theorem and Parseval to each column of $V$ gives the residual estimate after summing over columns. Orthogonal projection onto the stated span can only reduce the error. This proves the bound.

Run `python3 -I -B multi.py` for numerical checks of the approximation and a finite passive example. Numerical rank estimates play no role in the proof.
