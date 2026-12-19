# The first gap tide from the metric

[Overview](README.md) · [Affine coordinates](metric.md) · [Core response](core.md) · [Independent computation](verify.py)

For a smooth one-sided launch from the round, quiet data, the gap contraction along the outgoing generator starts one power of time later than the corresponding core contraction. In particular, if the linear marker drive $F_1$ is initially positive,
$$
 W_{\rm gap}(t)=\frac{\Sigma_0(c-2\Sigma_0)}4 F_1(0)\,t^3+O(t^4).
$$
The normalization here is the coefficient of the angular trace-free Hessian, with the null vector $U+n$ at the emitter. The coefficient of $F_1(0)t^3$ is about $0.03739558$ for the benchmark. This result concerns a fixed scalar harmonic of degree at least two. The Hessian and the higher-order terms depend on degree.

## An equation for curvature

Use launch time $t$ and affine distance $x$ in the gap with $R=e+b(t)x$, $p=b/R$, $s=R_t/R$. Partial time derivatives here hold $x$ fixed. Put
$$
 \mathcal L=\partial_t-\tfrac12 H\partial_x,\quad
 G=h_x,\quad V=\mathcal L h,\quad C=G_x+2pG,\quad
 I=pw-w_x/2,\qquad Q=\frac{3pw-2I+\psi}{2R^2}.
$$
The tide at the layer is $-e^2 C(t,0)$. The angular equation gives
$$
 V_x=-\tfrac32 p V+(\tfrac34 Hp-\tfrac32 s)G+Q,
 \qquad \mathcal L G=V_x+\tfrac12 H_xG .
$$
Differentiate, using $[\mathcal L,\partial_x]=H_x\partial_x/2$, $p_x=-p^2$, $s_x=p_t$ and $I_x=2(\psi_x-G)-3pI$. This gives
$$
 \begin{aligned}
 \mathcal L C
 &= (H_x+\tfrac34 Hp-\tfrac32 s) C
   +\tfrac34 p^2 V+ B G \\
 &\quad +\frac{-\tfrac32 p^2 w +3(pI-\psi_x)+4G-\tfrac32 p\psi}{2R^2},\\
 B&=\tfrac12 H_{xx}+\tfrac12 p_t-\tfrac14 pH_x-\tfrac78 Hp^2+\tfrac94 ps .
 \end{aligned}
$$
A useful check is that the last fraction equals $Q_x+pQ/2$. Both the shift $w$ and the perturbation $\psi$ of the angular metric enter it.

## Expansion along incoming rays

More generally let $T_i=t^i/i!$ and $F_1=fT_m+f_1T_{m+1}+O(t^{m+2})$ with $m\ge0$. Take the regularity needed for the Taylor expansions below, for example smooth active fields up to the corner. Write $S=\Sigma_0$, $p_0=c-2S$, $j_0=3c-a-8S$. Use $O_i$ for terms of degree at least $i$ in $(t,x)$ near launch. In the following expansions use $P_1=fT_{m+1}$ and $P_2=fT_{m+2}$.

The [surface equations](../HDBLAST_TIDAL_BENDING_20261219/intrinsic.md) with the [leading quiet-core orders](core.md) yield
$$
 \begin{aligned}
 q&=-P_1+(6c-8S-j_0/2)P_2-f_1 T_{m+2}+O_{m+3},\\
 b_K&=P_1+dP_2/2+f_1 T_{m+2}+O_{m+3},\\
 \theta&=-3cP_1-\lambda P_2/2-3cf_1 T_{m+2}+O_{m+3},\qquad
 \kappa=-D P_2+O_{m+3}.
 \end{aligned}
$$
The inner spatial curvature and material shear potentials start as $P_2$ and $P_2/2$. Thus $e^2G(t,0)$ starts as $3P_2/2$ and $e^2V(t,0)$ starts as $-P_2/4$. On the layer
$$
 pI-\psi_x=-p b_K+2\Sigma q-\frac{\kappa+\theta+L G}{3}
 =2\Gamma P_2+O_{m+3},\qquad
 \Gamma=-\frac{p_0d}4-\frac1{2e^2}+S(6c-8S-j_0/2).
$$
The $P_1$ and $f_1$ terms cancel because $p(t,0)+2\Sigma(t)=c$ identically.

Along the short incoming rays, the gap equations then give
$$
 \begin{aligned}
 G&=3P_2/(2e^2)+O_{m+3},&
 V&=(-P_2/4+3xP_1/2)/e^2+O_{m+3},\\
 w&=3x P_1+O_{m+3},&
 \psi&=-cP_2-3p_0 x P_1/2+O_{m+3}.
 \end{aligned}
$$
Indeed $I$ starts as $-3P_1/2$ and $\psi_x$ as $-3p_0 P_1/2$. The first nonzero source in the $\mathcal L G$ equation is $3P_1/(2e^2)$, integrated from $G(0,x)=0$. These orders can also be obtained by comparing successive homogeneous Taylor polynomials. The displayed order for $G$ implies $C=O_{m+2}$. The radial equations imply
$$
 (pI-\psi_x)_x=-4p(pI-\psi_x)-2pG-L C/3,
$$
so $pI-\psi_x=2\Gamma P_2+O_{m+3}$ holds off the layer as well.

In the curvature equation the $xP_1$ terms cancel between $V,w,\psi$. The coefficient multiplying $P_2$ in the source for $e^2\mathcal L C$ is
$$
 -3p_0^2/16+3B(0,0)/2+3\Gamma+3/e^2+3p_0 c/4=-3S p_0/2 .
$$
To check the reduction use $H=1$, $s=0$, $p_t=2S j_0$, $pH_x=2(1+\mu_0/e^4+2S j_0)$ and $H_{xx}/2=1-3\mu_0/e^4$ at the corner with $\mu_0/e^4=c^2-p_0^2$. Integrate the resulting linear transport equation from $C(0,x)=0$. The coefficient of $C$ is bounded and first affects the next order. This gives
$$
 \boxed{ W_{\rm gap}(t)=\tfrac32 S p_0 f T_{m+3}+O(t^{m+4}). }
$$
Thus the initial sign is fixed by the drive when $S,p_0>0$. A later reversal depends on the evolution. This is a local consistency calculation assuming the stated quiet-core orders and regularity. It provides no uniform estimate as the angular degree grows.
