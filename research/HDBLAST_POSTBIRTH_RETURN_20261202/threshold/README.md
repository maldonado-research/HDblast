# How large would an additional incoming wave have to be?

On the finest stronger-launch history, the shell starts the postbirth interval with 12,292.98 units of stored electromagnetic energy. Even if a new incoming wave has the most favorable timing and direction, reaching the original launch's endpoint particle kinetic density at *any* time in the interval requires **at least 51,672 units** in that additional drive, measured at the wall. This lower bound allows the new drive to change the field the shell radiates, and hence the field that scatters back. The calculation imposes the measured radius, births, charges, field coupling and original absorbing radial region. The test assesses what an alternative environment would have to deliver to this wall. [Numerical results](results.json) · [Continuum return bounds](../budget/)

The energy convention is cumulative **gross incoming comoving fluence**, $P=2\int a^4|I|^2\,dt$ in the model normalization. Each crossing contributes when it arrives, including repeated crossings of the same energy. The outer source's emitted energy would require propagation to its own surface and evaluation in its proper frame. Directed acceleration alone counts toward the kinetic energy target. A thermal target would impose additional conditions.

| Radial resolution | Original target density | Minimum total incident fluence to reach target anywhere | Minimum additional drive after allowing the modeled return | Minimum additional drive to reach target at the endpoint |
|---|---:|---:|---:|---:|
| Native | 0.018910 | 26,498 | 26,362 | 26,566 |
| Doubled | 0.019000 | 48,013 | 47,803 | 47,804 |
| Quadrupled | 0.019018 | 51,894 | 51,672 | 51,672 |

Fluence lower bounds in the table round down. The finite radial resolution affects the values appreciably through the modeled shell history. A further mechanism delivering the stated fluence could still miss the target through its timing, frequency content or the unavailable charge current. [Energy limit on the original histories](../../HDBLAST_POSTBIRTH_LAUNCH_20261202/budget/)

## An inverse of the current and leakage bound

Use shell proper time $t$, radius $a$, cumulative daughter rest weight $D$ and charge magnitude per rest mass $|Q|$. With $F=a^2E$ and $J=a^2 I$, let $U_0$ denote initial field energy. Write $C=a^4\rho_{\rm kin}$, and put $N=B+H$ for kinetic energy added at birth plus the upper allowance for contraction in the comoving energy convention. The squared available-current integral is $Z=\tfrac12\int(|Q|D/a)^2dt$. Let $L=2\int|F-J|^2dt$ be gross emitted energy through the wall. The earlier bound combines $C+L\le U_0+P+N$ and $C-N\le\sqrt{ZP}+\sqrt{ZL}$. It allows any elastic scattering that conserves kinetic energy.

For a specified local density target $\rho_*$, set $w=\max(0,\rho_*a^4-N)$. At a time the target is reached, the two inequalities require

$$
P\ge\max(0,w-U_0),\qquad
w\le\sqrt Z\big[\sqrt P+\sqrt{U_0-w+P}\big].
$$

Write $k=U_0-w$ and $x=w/\sqrt Z$ for $Z>0$. The right-hand side inside the brackets is increasing in $P$. At the least energy allowed by conservation it equals $\sqrt{|k|}$. For $x\le\sqrt{|k|}$, conservation gives the lower bound. For $x>\sqrt{|k|}$, solving the equality gives $P_{\min}=(x-k/x)^2/4$. If $Z=0$, a positive $w$ is impossible. The script independently checks all branches against direct bisection. [Implementation and validation](measure.py)

For each interval of tabulated input, the minimum radius and upper integrals for $N$ and $Z$ give a conservative cell lower bound. Lowering $w$ and increasing $Z$ can only relax the necessary conditions. The minimum of the cell bounds covers every instant in the proper-time window. Using the endpoint radius gives a separate bound for reaching the target at that endpoint. For the known parent incident waveform $I_0$ alone, the code integrates $2a^4|I_0|^2$ using four Gauss nodes, exact up to roundoff for the piecewise-linear inputs. The reverse triangle inequality gives an additional bound on the *change in the full incident wave* as $[\sqrt{P_{\min}}-\sqrt{P_0}]_+^2$. On the finest grid, that change must carry at least 51,868 units to reach the target anywhere. The changed wave includes radiation returned by the radial region.

## Separating externally added drive from radiation scattered back

Define $I=I_0+\mathcal R(E-E_0)+w_{\rm ext}$, where $\mathcal R$ is the causal return operator of the existing radial region with zero change in the outer incoming characteristic. The additive waveform $w_{\rm ext}$ is measured where it reaches the wall. It includes any additional inward signal left after subtracting the known local response. Initial field storage is fixed. The full-window norm $y=\sqrt{2\int a^4|I|^2dt}$ accounts for all interference. The [return calculation](../budget/) supplies conservative constants $h,b,S_0$ for this trajectory. The forward triangle bound in the presence of the added wave gives

$$
y\le \|w_{\rm ext}\|+h+b\sqrt{S_0+y^2},\qquad \|w_{\rm ext}\|^2=2\int a^4|w_{\rm ext}|^2dt .
$$

Here $S_0$ bounds initial energy plus nonincident supply. The term containing $b$ bounds the return generated by the changed field even as the added wave drives that field harder. Since $0\le b<1$, the function $y-h-b\sqrt{S_0+y^2}$ increases for $y\ge0$. The full window must have $y\ge\sqrt{P_{\min}}$ whenever the target is reached, so substituting this lower value and flooring at zero bounds the independently added drive. For the finest grid the upper bound on all the modeled incident fluence with zero added drive is 0.103. The required lower bound on total incident fluence with arbitrary drive is 51,894. This separation assumes the same geometry, linear collar operator, wall law, births and initial storage throughout.

Run the threshold diagnostic on regenerated histories and the regenerated return budget from the new study directory.

```sh
python -I -B threshold/measure.py --research .. --histories /tmp/hdblast-histories \
  --budget budget/results.json --output /tmp/hdblast-thresholds.json
```
