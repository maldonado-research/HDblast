# Can there be a second large burst before time 500?

[Mode study](README.md) · [Input samples](crossings.csv) · [Check the margins](decay.py)

**For the linear test waves, the late interval admits a bound at every time.** Call the time of crossing 256 $t_b$. It is about 232.535 in the reference example and 191.268 in the narrow one. Subject to the background inequalities below, for every momentum in the chosen band, every input phase and $t_b\le t\le500$,

$$
 \mathcal H_X(t)\le1.22\,e^{-3(N-N_b)-\Gamma(t-t_b)}\mathcal H_X(t_b),\qquad
 \mathcal H_X=\tfrac12[\dot X^2+(p^2+U'')X^2].
$$

The estimate assumes the same unforced wave equation and a homogeneous expanding background with constant damping. It controls absolute wave energy after the measurement window. There is no corresponding conclusion about amplification between earlier samples.

## Background margins

In both runs $t_b>190$, $S_b<7\times10^{-6}$, $r_b>10^{-5}$, $k_b=R_b^{-2}<3\times10^{-57}$, $E_b=\rho_b(2+\rho_b)+m k_b^2<0.011^2$, and $p_b/M<0.21$ throughout the band. These are numerical premises. Monotonicity of $E$ on the expanding branch gives $H<0.011$, so $\Delta N<3.5$. Since $r\ge r_b e^{-4\Delta N}$, the ratio $k/(2r)$ stays below $3\times10^{-57}e^7/(2\times10^{-5})$. Consequently $H^2\ge2r-k>0$ and $\dot H=k-2mk^2-(1+\rho)(3v^2+4r)<0$. The smooth bounded solution continues to time 500.

As in the [homogeneous late-time estimate](https://github.com/maldonado-research/HDblast/blob/main/research/HDBLAST_IGNITION_20270101/tail.md), $\dot S=-(3H+\Gamma)v^2$ bounds $|\phi/f|<0.009$. For either width, $\operatorname{sech}^2 y\ge1-y^2$ then implies $2U\ge79\phi^2$, $\phi U'\ge1.99U$ and $|\phi v|\le S/\sqrt{79}$. With $\beta=0.02$ let $L_s=S+\beta\phi v+\tfrac12\beta\Gamma\phi^2$. It lies between $0.997S$ and $1.003S$. Thus

$$
 \dot L_s=-(3H+\Gamma-\beta)v^2-\beta\phi U'-3\beta H\phi v
 \le-(0.0398-0.06\times0.011/\sqrt{79})S \le -0.039L_s,\qquad
 \int_{t_b}^{500} S\,dt \le \frac{1.01S_b}{0.039}.
$$

## Wave energy estimate

Put $d=e^{-3\Delta N-\Gamma\Delta t}$ from crossing 256 and $Y=X/\sqrt d$. Absorb the constant part of damping into the reference frequency $\nu=\sqrt{M^2+p^2-\Gamma^2/4}$. One has $M<15$, $\nu>8.9$ and $\nu/M>0.99999$. The wave equation becomes

$$
 \ddot Y+(\nu^2-B_w)Y=0,\qquad
 B_w=M^2(4z^2-3z^4)+(9H^2+6\Gamma H)/4+\tfrac32\dot H .
$$

For $Z=(\sqrt\nu Y,\dot Y/\sqrt\nu)$ the symmetric part of its evolution matrix has diagonal entries $\pm\dot\nu/(2\nu)$ and off-diagonal entry $B_w/(2\nu)$. The maximum logarithmic growth of $\|Z\|$ is bounded by the integral of $(|\dot\nu|+|B_w|)/(2\nu)$. Use decreasing $\nu$, $z^2\le S/D$, $\int H^2dt\le0.011\Delta N$ and $\int|\dot H|dt\le0.011$. This yields

$$
 \log\frac{\|Z(t)\|}{\|Z(t_b)\|}
 \le \tfrac14\log[1+(0.21/0.99999)^2]
 +\frac{2(15)(1.01)(7\times10^{-6})}{0.99999(0.1)(0.039)}
 +\frac{(9\times0.011+6\times0.05)3.5/4+1.5\times0.011}{2\times8.9}
 < 0.086 .
$$

Finally let $w=\sqrt{M^2+p^2}$. The matrix taking $(\sqrt w X,\dot X/\sqrt w)/\sqrt d$ to $Z$ has diagonal entries $\sqrt{\nu/w}$ and $\sqrt{w/\nu}$ and a single lower entry $(3H+\Gamma)/(2\sqrt{w\nu})$. Its norm and the inverse norm are below $1.005$. At $t_b$ we have $U''=M^2$. Later $0<U''\le M^2$ and $w$ decreases, so the prefactor in the stated energy bound is at most $1.005^4 e^{2(0.086)}<1.22$. Run **python3 -IB decay.py** to check the numerical assumptions and constants.
