# Why stronger contacts can produce fewer pairs

[Study guide](README.md) · [Interactive comparison](https://maldonado-research.github.io/HDblast/delay/) · [Data](delay.csv) · [Independent calculation](independent.py)

Take $N$ occupied, fresh donors coupled in turn to an initially empty band of $K$ matched pair modes. Use ideal short pulses with common angle $0<\theta\le\pi/2$, $c=\cos\theta$, $p=1-c^2$. An isolated contact converts with probability $p$ in an empty band. Number the pulses from 1. In the interaction picture let $u_j$ be the unit direction addressed by pulse $j$.

With $F_j=I-(1-c)u_ju_j^\dagger$ and $B_j=F_j\cdots F_1$, $B_0=I$, the [covariance recursion](../HDBLAST_SHARED_20261215/shell.md) gives
$$
 C_j=I-B_jB_j^\dagger,\quad
 S_j=\operatorname{Tr} C_j,\quad
 S_j-S_{j-1}=p\,a_j^2,\qquad a_j=\|B_{j-1}^\dagger u_j\|.
$$
Thus the next pulse sees a vacancy weighted by its overlap with **all** previous contacts. The ordered product encodes both conversion and reabsorption.

## A ceiling specific to complete pulses

If $c=0$ then $F_{j-1}$ projects off $u_{j-1}$. All factors are contractions. For $j>1$,
$$
 a_j^2\le\|F_{j-1}u_j\|^2=1-|\langle u_{j-1},u_j\rangle|^2.
$$
For equal spacings and overlap modulus $g$ this gives $S_N\le1+(N-1)(1-g^2)$. The bound applies to complete pulses. A partial pulse keeps some vacancy in the addressed combination, so its successor can add particles even when the two directions nearly coincide.

For the chart $K=N=64$, adjacent frequencies differ by $W/K$, the elapsed time is $T$, $x=WT/(2\pi)$ and the $N-1$ gaps each last $T/(N-1)$. At $x=10$,
$$
 g=\left|\frac{\operatorname{sinc}(10/63)}{\operatorname{sinc}(10/(63\cdot64))}\right|
 \simeq0.9590774,\qquad \operatorname{sinc}(z)=\frac{\sin(\pi z)}{\pi z}.
$$
Even forgetting all earlier contacts except the previous one bounds the complete-pulse mean by 6.051. Matrix propagation gives 5.09003. With $p=1/2$ it gives 10.15166. The ranking switches at wider separation. At $x=63$ all 64 directions are orthogonal, giving 64 and 32 respectively. Neither choice optimizes over schedules.

## Dense pulses at fixed elapsed time

Fix $W,T$ and let $N$ increase, with the same nonzero pulse angle. For $u_j=e^{i\Omega t_j}u$ with centered spectrum of width at most $W$, $\|u_j-u_{j-1}\|\le d=WT/[2(N-1)]$. Centering changes only an irrelevant phase. More generally use any uniform upper bound $d$ after aligning those phases. Since $F_{j-1}u_{j-1}=c u_{j-1}$,
$$
 a_j\le c a_{j-1}+d\le c^{j-1}+d/(1-c).
$$
Squaring and summing yields
$$
 1-c^{2N}\le S_N\le1-c^{2N}+
 \frac{p(2d+Nd^2)}{(1-c)^2}.
$$
The lower bound uses $\det(B_NB_N^\dagger)=c^{2N}$ and $1-\prod_i\lambda_i\le\sum_i(1-\lambda_i)$ for squared singular values in $[0,1]$. Therefore the mean tends to **one** for any fixed angle in the stated range, uniformly in the number of band modes. This limit demands arbitrarily frequent fixed-area impulses. It differs from keeping the rate of contacts, the total pulse area or the total interaction time per donor fixed.

## Two routes to the numerical table

[delay.py](delay.py) propagates $B_j$ and returns $K-\|B_N\|_{\rm F}^2$. The check in [independent.py](independent.py) works only with the overlap matrix $G_{ij}=\langle u_i,u_j\rangle$. In the centered equally spaced band, with $z=x(i-j)/(N-1)$, the finite geometric sum gives $G_{ij}=\operatorname{sinc}(z)/\operatorname{sinc}(z/K)$ on this grid.

Write the shell amplitude for incident donor amplitudes $b_j$ as $\sum_j u_j v_j$ after absorbing a common phase in the donors. The increment at step $j$ is $v_j=\sin\theta\,b_j-(1-c)\sum_{\ell<j}G_{j\ell}v_\ell$. With $G_<$ denoting its strictly lower triangular part, the response matrix is $R=\sin\theta[I+(1-c)G_<]^{-1}$. The normalized count is $\operatorname{Tr}(R^\dagger G R)$ for equally filled independent donors. This checks the original calculation without constructing the free-evolution directions or multiplying the shell blocks.
