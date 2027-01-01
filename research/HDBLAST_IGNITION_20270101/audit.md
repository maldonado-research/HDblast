# Checking the climb with the gravitational constraint

The independent integration gives **64.5259902 e-folds** between the first two zeros of $\ddot R/R$ after the pulse. The field reaches its highest point early in that interval. Radiation accounts for **0.999999408** of the expansion budget at the chosen cutoff $t=500$.

## Direct integration

The [main calculation](climb.py) evolves $H$. The [check](audit.py) evolves only $N=\log(R/2),m,\phi,v,r$ in proper time and takes the positive square root at every integration stage. With $B=1$ and $u=m/R^4$,

$$
\rho=\tfrac12 v^2+D\tanh^2(\phi/f)+r,\qquad
\mathcal E=\rho(2+\rho)+u,\qquad H=\sqrt{\mathcal E-R^{-2}}.
$$

This form avoids subtracting nearly equal numbers when $\rho$ is small. The run starts at $R=2$, $m=8$, $\phi=v=r=0$ and uses $A=0.552$, $D=0.1$, $f=\delta=\Gamma=0.05$. The solver stops at pulse shutoff to start a new integration with zero drive. The acceleration test from then on is

$$
\frac{\ddot R}{R}=\mathcal E-2u-(1+\rho)(3v^2+4r).
$$

| Event | Proper time $t$ | $N$ | $H$ | $\phi$ |
|---|---:|---:|---:|---:|
| Pulse ends | 0.05 | 0.021150445 | 0.313771920 | 0.013394812 |
| Acceleration starts | 0.235267693 | 0.071846909 | 0.254815911 | 0.081844304 |
| First field turn | 5.741237261 | 2.240126247 | 0.455146400 | 0.274684304 |
| Acceleration first ends | 141.874007785 | 64.597837120 | 0.424811328 | 0.050545779 |
| Fixed cutoff | 500 | 67.881915877 | 0.001419066 | $4.71784\times10^{-8}$ |

The remaining mass per side is $0.5465708034$ after shutoff. The curvature magnitude $(HR)^{-2}$ grows from $1.07790\times10^{-56}$ at the end of this accelerating interval to $1.35660\times10^{-54}$ at the cutoff. The count of accelerating e-folds excludes any later episodes during the field oscillations.

## What counts as 99% radiation?

The surface fraction $r/\rho$ first reaches 0.99 after exit at $t=255.4461848$. The share $q=2r/\mathcal E$ compares the linear radiation contribution with a budget that also includes $\rho^2$ and the bulk term. At the same instant $q=0.9899946800$. The distinction matters here because the remaining field oscillates.

| Event | Proper time $t$ | $q$ |
|---|---:|---:|
| First upward crossing | 255.4574405 | 0.9900000000 |
| Local maximum | 255.4976177 | 0.9900077368 |
| Downward crossing | 255.5551369 | 0.9900000000 |
| Local minimum | 255.5845812 | 0.9899972254 |
| Second upward crossing | 255.6093710 | 0.9900000000 |

The code checks the signs of $\dot q$ at all three crossings and locates the intervening extrema on a shorter integration with smaller steps. Here $\dot r=\Gamma v^2-4Hr$ and $\dot{\mathcal E}=-2H[(1+\rho)(3v^2+4r)+2u]$. Near a field turn, $v^2$ becomes small and radiation continues to dilute while its source weakens. No further 0.99 crossing was detected through $t=500$. These fractions describe the energy budget. They do not establish thermal equilibrium.

## Reproduction

Run **python3 -IB audit.py** in this directory. The program runs independently of the saved tables. Tested with Python 3.12.14, SciPy 1.17.0 and NumPy 2.3.5.

Adaptive DOP853 used relative tolerances $2\times10^{-11}$ and $2\times10^{-13}$, with absolute tolerances $10^{-5}$ times as large. Both runs limited pulse steps to $\delta/32$. The refinement halved the maximum step from $0.08$ to $0.04$ on the climb, from $0.04$ to $0.02$ after exit and from $0.002$ to $0.001$ for the two local extrema. The maximum absolute changes over the recorded points were about $2.1\times10^{-8}$ in $t$ and $2.5\times10^{-9}$ in $N$. These are numerical convergence checks. They give no rigorous error bound or guarantee beyond the cutoff.
