# Recovering the shape of the interaction from finite intervals

[Reproduction](windows.py) · [Wall action](action.md) · [Oscillator feedback](feedback.md)

Can one reconstruct the coupling without measuring the individual oscillators? In this model, the answer depends on which other channels are known. This test uses full signed scalar traces, incoming characteristics, radius and the total matter density and pressure on the wall. It treats those histories as ideal data. It never reads the mode occupations or the separate quantum stresses in the fit.

## Eliminating the oscillator state

Use $v=\dot\Phi$, $Y=|\Phi|^2$, $D=\sum_j\lambda_j|\Phi_j|^2/R^2$, $H=Z\mu^2$. Dots use receiver proper time. Here $\rho,p$ include both matter components and exclude tension. Define the force left over after accounting for the classical action and the excess density minus three times pressure,
$$
 \mathcal R_j=S_j-v_j-Z\left[R^{-3}\frac{d(R^3v_j)}{d\tau}+\lambda_j\Phi_j/R^2\right]-H\Phi_j,\qquad
 \mathcal T=\rho-3p-2Z(D-|v|^2)-4HY .
$$
For the prescribed finite Hamiltonian the same variance difference $\Delta$ occurs twice,
$$
 \mathcal R=\frac{\xi\Delta}{4R^2}\partial_\Phi F,\qquad
 \mathcal T=\rho_q-3p_q=\frac{\xi\Delta F}{R^2}.
$$
For a radial mass squared $F(Y)>0$ this implies
$$
 \frac{2\Phi\cdot\mathcal R}{Y\mathcal T}=\frac{d\log F}{dY}
$$
when $Y\mathcal T\ne0$. The ratio must have the same value on different visits to the same $Y$. It determines shape up to an overall factor on a connected, sampled interval. The result depends on the chosen interaction and subtraction. It does not establish that this sector is quantum. Another system with the same force and stress relation could pass the test.

For $F=g^2[Y/c-1]_+^r$ with $c=\phi_c^2>0$ and $r>1$, a version free of divisions holds even at zero signal,
$$
 (Y-c)\mathcal R=(r/2)\mathcal T\Phi .
$$
When $Y\le c$ both sides vanish. On the active interval this follows directly from the derivative of $F$. Neither $g$ nor $\xi$ appears explicitly in this identity. The histories can still depend on both.

## A test without estimating acceleration

On a first interval with nonzero change in $R^3\sum\Phi_j\times v_j$, the charge equation gives
$$
 Z=\frac{\int R^3\sum_j\Phi_j\times(S_j-v_j)d\tau}{[R^3\sum_j\Phi_j\times v_j]} .
$$
The radial force drops out. On a cold initial interval with zero spectator stress, integrate $(\rho-p)/2-2ZD/3=HY$ to determine $H$ provided $\int Y d\tau>0$. This cold interval is assumed known. A late interval with $F=0$ need not be cold.

For a weight $w$ vanishing at both ends of a window, integration by parts gives
$$
 A(w)=\int wR^3\Phi\cdot\mathcal R\,d\tau
 =\int R^3\left\{w[\Phi\cdot(S-v)+Z|v|^2-ZD-HY]+Z\dot w\,\Phi\cdot v\right\}d\tau .
$$
Thus with $C(w)=\int wR^3Y\mathcal T\,d\tau/2$, the equation to test is
$$
 A(wY)=cA(w)+rC(w).
$$
Two independent rows identify $c,r$ in noiseless data. In practice use four rows and ordinary least squares. If all windows are inactive the matrix vanishes. Nearly identical field intensities can also make the columns nearly proportional.

## Numerical exercise

Run from this study directory with NumPy and SciPy.

    OPENBLAS_NUM_THREADS=1 python3 -IB windows.py --transfer

Omitting --transfer skips the second trajectory. Use [the coupled solver](surface.py) with 320 radial cells, $Z=0.05$, $\mu=8$, $\xi=10^{-4}$, $g=1$, $\phi_c=0.0055$, $r=3$, samples every 0.00025 emitter age to 0.42. Use B with degree five and 256 spectator levels for calibration. The window endpoints are indexed by emitter age $u$ but all quadratures use the measured receiver age. Infer $Z$ on $0\le u\le0.04$ and $H$ on $0.02\le u\le0.04$. Fit four adjacent windows of width 0.02 between 0.06 and 0.14. With $x$ the receiver time rescaled linearly from zero to one in each window, use $w=x^3(1-x)^3$ and composite Simpson quadrature.

The fit returns $Z\simeq0.05000000$, $\mu^2\simeq64.0000002$, $\phi_c\simeq0.005500010$, $r\simeq2.999992$. The column-normalized condition number is about 30. The residual is the Euclidean norm of the window discrepancies divided by that of the corresponding left sides.

| Data used to test the equations | Relative residual |
|---|---:|
| B, four fitting windows | $8.06\times10^{-8}$ |
| B, thirteen further windows through age 0.40 | $1.88\times10^{-6}$ |
| A, degree four and 128 levels, all 17 windows without refitting | $4.29\times10^{-7}$ |
| B, every eighth sample retained, refitted and tested on later windows | $0.00806$ |
| B, pressure multiplied by 1.001 throughout, refitted and tested on later windows | $0.0894$ |

The pressure bias changes the inferred exponent to about 3.10. Subtracting the large classical stress contribution makes a small calibration error important. The windows were selected during simulation analysis. This is an internal equation check on synthetic histories at finite resolution. It neither predicts a new trajectory from radiation data nor demonstrates sensitivity in an astronomical experiment.
