# Does the thermal return survive a changing launch?

[Study](README.md) · [Frozen response](bank.md) · [Reproduce with Python 3.12 and NumPy](startup.py) · Numerical example

**The delay correlation survives in this model. Most of the power still returns to the inlet.** At age 0.10001 a delayed copy has a real field correlation near 0.637 after phase alignment. The direct field and the resonator output have much smaller correlations, 0.0514 and 0.0367. This example starts from empty and adds an explicit assumption about correlations between different times. It is independent of the stationary proof.

## Which field is prepared?

Use the source age $s$ in units of the anti-de Sitter radius with light speed one. At $q=1.1\times10^{-8}$ take $\omega_n=\sqrt{n^2-1}/(1.8q^{1/3})$, $n\ge2$, in the band from 680000 to 22560000. Even and odd values of $\lfloor\omega_n/80000\rfloor$ feed separate branches. The respective lifetimes $T$ are 0.00016 and 0.00032, and the centers $\Omega$ are 5320000 and 5400000. These centers align the first return, at delay $\Delta=\pi/80000$.

The launch fraction is $w=\sin^2(5\pi s)$ through age 0.1 and unity afterward. Write $\xi=\int_0^s w(t)\,dt$, $e=1.8$, $A=\sqrt{1+e^2}$ and $g=3A/e-e/A$. The prescribed gross density and temperature are
$$
\Sigma_0=(A-\sqrt{A^2-8/e^2})/(2e),\quad
\Sigma=\frac{g}{8+(g/\Sigma_0-8)\exp(g\xi)},\quad
\Theta=10^6\sqrt{\Sigma/0.10278215}.
$$
The gross density provides a temperature scale before any subtraction for material reserves or stored energy.

Give each independent carrier a zero-mean complex random amplitude of unit variance, held fixed throughout launch. Modulate it deterministically with the real envelope
$$
x_n(s)=\sqrt{w(s)}\,n\omega_n/\sqrt{\exp(\omega_n/\Theta(s))-1}.
$$
The factor $n$ combines $n^2$ independent copies in power. A common normalization cancels. In a frame rotating at $\Omega$, the summed covariance between $s$ and $t$ is $\sum_n x_n(s)x_n(t)\exp[i(\omega_n-\Omega)(s-t)]$. Divide its real part by $\sqrt{X(s)X(t)}$, where $X=\sum_n x_n^2$, to compare times separated by $\Delta$. Instantaneous thermal powers alone do not imply this covariance. Phase renewal or a finite bath memory could change it.

## Propagation from empty

In each carrier frame use $z=1/(2T)+i(\omega_n-\Omega)$ and solve $y'=-zy+x/(2T)$ from zero. An instantaneous steady approximation would give $y=Hx$ with $H=1/(2Tz)$. Instead integrate the oscillatory exponential exactly for a piecewise linear envelope. For step length $\ell$, put $r=\exp(-z\ell)$ and $L=(1-r)/(z\ell)$. Then
$$
y_{j+1}=r y_j+H[(L-r)x_j+(1-L)x_{j+1}].
$$
The constant rotation at $m=1$ gives transmitted amplitude $-d(x+4y)$, with $d=2/(5\sqrt5)$. The returned amplitude is $c(x-0.4y)-0.8dy$ with $c=11/(5\sqrt5)$. The real correlation of the two transmitted components equals $\mathrm{Re}\sum_n x_n y_n/\sqrt{X\sum_n|y_n|^2}$. Write $Y,R$ for the two powers and $B=0.8T\sum_n|y_n|^2$ for storage. Check $X-Y-R=B'$ using the state equation.

| Age | Branch | $Y/X$ | Frozen $Y/X$ | $R/X$ | $B'/X$ | Component correlation |
|---:|---|---:|---:|---:|---:|---:|
| 0.00004 | Fast | 0.03240094 | 0.03398063 | 0.96659574 | 0.00100332 | 0.13318 |
| 0.00004 | Slow | 0.03218859 | 0.03301193 | 0.96728665 | 0.00052477 | 0.13164 |
| 0.10001 | Fast | 0.03403384 | 0.03403339 | 0.96596682 | −0.000000657 | 0.05145 |
| 0.10001 | Slow | 0.03303790 | 0.03303747 | 0.96696275 | −0.000000653 | 0.03674 |

At age $10^{-8}$ the component correlation exceeds 0.9999 in both branches, yet input power is less than $3\times10^{-14}$ of its value at age 0.1. A high normalized correlation can occur while almost no energy is present. At age 0.10001 the negative storage rate means the output and return draw slightly on energy already stored.

Run **python3 -IB startup.py**. The calculation includes 43,711 fast and 43,878 slow frequencies. Each interval between the 13 sampled ages and the initial point is subdivided to a maximum step of 0.0002, then halved twice. The last refinement changed sampled transmission and return fractions by less than $6\times10^{-10}$ and component correlations by less than $5\times10^{-9}$. Energy residuals relative to incident power were below $2\times10^{-14}$. These are numerical checks at the sampled ages. The prescribed modulation may generate sidebands and require work. This calculation does not evolve the angular redistribution, bath, shell response or preparation cost.
