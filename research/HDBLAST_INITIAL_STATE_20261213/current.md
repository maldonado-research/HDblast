# Which part of the current still depends on the cutoff?

For a prescribed smooth history the energy and the current can have different limits. Here we keep the **sharp canonical ball** of the [pair study](https://doi.org/10.5281/zenodo.25142899). At a fixed positive time, removing the logarithm from the energy can give a converging answer while the mass derivative keeps oscillating. A specific preparation of the incoming state removes the leading oscillation.

## Statement

Work at one site in [the local model](uv.md). Write $h=(p+F,m)$, $v=(F',m')$, $\Gamma\cdot h=H$, and $C$ for the transported occupied projector. Let $N$ be the instantaneous negative projector. Define the four derivatives of the energy at fixed $C$ by
$$
 \mathcal I_K=\frac{q^2}{(2\pi)^3}\int_{|p|\le K}
                   \operatorname{tr}[\boldsymbol\Gamma(C-N)]\,d^3p .
$$
The first three are the electric current in the adopted sign convention. The fourth multiplied by $\mu$ gives the derivative with respect to the relative scale factor $\alpha$ when $m=\mu\alpha$. The exact work identity is $D_K'=v\cdot\mathcal I_K$.

Take $F,m$ of class $C^4$ on a fixed finite interval, with bounded derivatives and $m$ bounded away from zero. Use $n\in S^2$, $e=(n,0)$, $\Pi_e=I_4-ee^\top$, normalized angular average $\mathbb E_n$, and
$$
 \mathsf B=\mathbb E_n\Pi_e=\operatorname{diag}(2/3,2/3,2/3,1),\qquad
 S(T)=\int_0^T F(\eta)\,d\eta,\qquad
 Z_K=\frac{q^2}{6\pi^2}\log(K/p_0)
$$
with fixed $p_0>0$. For the instantaneous vacuum let $b=1$, for the prepared graph of [the energy calculation](uv.md) let $b=0$. Uniformly on compact intervals of **positive** times,
$$
\begin{aligned}
 \mathcal I_K(T)={}&\tfrac32 Z_K\mathsf B v'(T)+\mathcal I_{\rm fin}(T;p_0)\\
 &-b\frac{q^2}{4\pi^2 T}
  \mathbb E_n\left[\Pi_e v(0)\cos(2KT+2n\cdot S(T))\right]+O(K^{-1}).
\end{aligned}
$$
The continuous finite part depends on the history and preparation. With $F'(0)=0$ only the fourth component has a leading oscillation. Its angular factor reduces to $m'(0)\cos(2KT)\operatorname{sinc}(2|S|)$, where $\operatorname{sinc}(x)=\sin(x)/x$ with value one at zero. A nonzero initial mass slope thus gives an obstruction to pointwise convergence after just the local subtraction at every sufficiently small fixed positive time. The amplitude may be extremely small.

## Derivation

Set $p=rn$, $A=H/\omega$, $P=1-N$, $G=[P',P]$, $W'=GW$, $W(0)=1$, and $\Theta'=\omega$, $\Theta(0)=0$. Subscripts 0 indicate contact. The unitary $W$ maps $P_0,N_0$ onto $P,N$. In the parallel frame put
$$
 L=P_0 W^\dagger C W N_0,\qquad B=P_0W^\dagger G W N_0
 =-\frac{P_0 W^\dagger(\Gamma\cdot v) W N_0}{2\omega}.
$$
The [amplitude estimate](uv.md) gives $L=O(r^{-2})$ uniformly in time and diagonal deviations from $N_0$ of order $r^{-4}$ by unitarity. Since $G$ has zero diagonal blocks and norm $O(r^{-1})$, the commutator equation becomes
$$
 L'+2i\omega L=-B+O(r^{-5}).
$$
Define $L_1=-B/(2i\omega)$ and $L_2=-L_1'/(2i\omega)$. Then
$$
 L(T)=L_1(T)+L_2(T)
 +e^{-2i\Theta(T)}\big[L(0)-L_1(0)-L_2(0)\big]+O(r^{-4}).
$$
Indeed $L_2'$ and $L_2''$ are $O(r^{-3})$. Integrating the residual $L_2'$ against the oscillating phase by parts once gives $O(r^{-4})$. All estimates use a fixed history, with uniform constants on the angular sphere. For an initial graph from $N_0$ to $P_0$ of slope $L_1(0)$, its orthogonal projector has upper off-diagonal block $L_1(0)(1+L_1(0)^\dagger L_1(0))^{-1}$ on the negative space. Thus $L(0)-L_1(0)=-bL_1(0)+O(r^{-6})$.

The trace of $\Gamma_a P\Gamma_b N$ equals $2(\delta_{ab}-h_a h_b/\omega^2)$ by Clifford multiplication. Consequently the actual vector contribution of $L_1(T)$ and its adjoint vanishes exactly, since $L_1$ has an imaginary coefficient. Differentiating its numerator to obtain $L_2$ introduces $v'$ and terms smaller by at least one power of $1/r$ from $W'$ or $\omega'/\omega$. After multiplication by $W$ and $W^\dagger$, the leading term is $P(\Gamma\cdot v')N/(8\omega^3)$. Counting the adjoint, the nonoscillating vector trace is $\Pi_e v'(T)/(2r^3)+O(r^{-4})$.

In the initial term use $W=1+O(r^{-1})$ and $\Theta(T)=rT+n\cdot S(T)+O(r^{-1})$. The leading vector trace of the initial block and its adjoint is
$$
 b\,r^{-2}\Pi_e v(0)\sin(2rT+2n\cdot S(T)).
$$
After multiplication by $r^2$ the next term is $r^{-1}\operatorname{Re}[a(n,T)e^{-2irT}]$ for some bounded coefficient independent of $r$, with remainder $O(r^{-2})$. To see the expansion, factor $r$ from $\omega$, Taylor expand in $1/r$ around zero, and integrate $G$ once to expand $W$ through order $1/r$ with error $O(r^{-2})$. All denominators are bounded away from zero after the factorization for large enough $r$. The term in $1/r$ has tail integral $O(1/(KT))$ by integration by parts. Ordinary radial integration of the sine gives the stated upper endpoint cosine. The local trace gives the logarithm using angular measure $q^2/(2\pi^2)$. Finite radii, lower endpoints and convergent remainders define $\mathcal I_{\rm fin}$.

## Limiting work and its scope

Use the same reference scale in the energy and the current. By [the energy estimate](uv.md),
$$
 D_{\rm fin}=\lim_{K\to\infty}
 \left(D_K-\tfrac34 Z_K
 [v(T)\cdot\mathsf Bv(T)+b\,v(0)\cdot\mathsf Bv(0)]\right).
$$
On any positive time interval $[a,d]$, integrate the exact work identity **before** taking the limit. The local logarithms cancel, the initial logarithm is constant, and the cosine integrates to zero in the limit by the Riemann–Lebesgue lemma. Therefore
$$
 D_{\rm fin}(d)-D_{\rm fin}(a)
      =\int_a^d v(T)\cdot\mathcal I_{\rm fin}(T;p_0)\,dT .
$$
For instantaneous data, set $T=d/K$, $d>0$. In the radially weighted integrand all terms besides the leading sine and the inner ball cost at most $O(1+\log K)$ uniformly. Replacing $S(T)$ by zero in the sine costs $O(1)$ in this limit. Hence
$$
 \lim_{K\to\infty}K^{-1}\mathcal I_K(d/K)
 =\frac{q^2}{4\pi^2d}\mathsf Bv(0)(1-\cos(2d)).
$$
For the first graph the limit on the left is zero, although the $1/r$ term in the radial integrand need not converge uniformly at contact. [Adding a second term to the graph](contact.md) gives uniform convergence of the locally subtracted current through contact.

The argument also works for globally $C^2$, piecewise $C^4$ histories with uniformly bounded derivatives on finitely many pieces. The block $L_2$ is continuous at joins and the one-sided boundary terms from integrating $L_2'$ by parts cost $O(r^{-4})$. The same argument permits a normalized volume average under uniform smoothness bounds. One can also recover $\mathcal I_{\rm fin}$ at fixed positive time by averaging the locally subtracted currents uniformly over cutoff radii between $K$ and $2K$, subtracting at each radius before averaging.

This establishes a finite-part work identity for smooth prescribed histories. It neither identifies a unique covariant renormalization nor allows the history to change with the cutoff in the proof. It does not establish convergence of a coupled shell. The short-time behavior for an instantaneous vacuum is a separate issue. See [the weak ramp](uvexample.md) for a direct example.
