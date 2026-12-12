# Checking the signed echo along both families of rays

On the lower exploratory mixture ($f=-1.134765625$), reversing the sign at the donor changes whether the receiver has enough scalar energy left to reach the crest. A smooth turnoff reverses which sign receives more total energy. The useful comparison is the scalar energy after the return and damping losses.

| Mixture | Taper | $\eta$ | Gross incident $W$ | Sent back $W_L$ | Scalar energy above crest at last ray |
| --- | ---: | ---: | ---: | ---: | ---: |
| Lower | 0 | −1 | 1.37937193 | 0.04491428 | +0.000025639 |
| Lower | 0 | +1 | 1.37815192 | 0.04816865 | −0.000017162 |
| Lower | 20% | −1 | 1.37637734 | 0.04171687 | +0.000027595 |
| Lower | 20% | +1 | 1.37728298 | 0.04720394 | −0.000016240 |
| Upper | 0 | −1 | 1.38759728 | 0.05705863 | −0.000011121 |
| Upper | 0 | +1 | 1.38750252 | 0.05591220 | −0.000001052 |

The upper mixture is $f=1.8154296875$. The final column is $V(\phi)+u^2/2-0.01272$ at the receiver. This is an energy density. The two preceding columns include the volume factor $a^3$ per unit solid angle. The solver stops at the final outgoing cut. Positive excess alone cannot establish a crossing because the field keeps losing energy after this cut.

## What the second solver checks

[check.py](check.py) uses the [earlier double-null equations](../../HDBLAST_RETURN_FEEDBACK_20261212/rays/) with a new moving grid and the [coherent boundary law](../general.md). The script imports launch preparation and quadrature from that study. It reads no results from the outgoing solver. Its independent variables are donor emission time $s$ and receiver return time $y$ from first light. The receiver lies on $y=Y_w(s)$, the donor on $y=Y_d(s)$ once returns begin. For a ray received at $s$, the signed amplitude inserted in the donor equations is

$$
I(s)=\eta Y_d'(s)\left[\sqrt{a^3/2}(j-bu)\right]_{y=Y_d(s)}.
$$

Both signs here have $|\eta|=1$, so $I^2=Q$. This implementation specializes to these two choices. The receiver drive from the donor is $j=\sqrt{2/a^3}\,h(I-c^Tx)/Y_w'$. When the gate closes smoothly, both the prompt term and the oscillator coupling taper. The force on the modes and their radiative damping then both scale as $h^2$. The donor radius evolves using its velocity directly. We integrate $E'=Q-P$ and compare with $E_0/2+\|x\|^2+\int(1-h^2)Q\,ds$. In [results.json](results.json), `absorbed` counts all incoming proper energy at the donor and `admitted` counts the part weighted by $h^2$.

An initial break in the waveform slope can propagate through repeated round trips. Interpolating a smooth polynomial through such a break can spread its error over neighboring samples. To resolve the breaks, start with $s_0=0$ and let $s_1$ be the donor's first return contact. Each new front satisfies

$$
Y_d(s_{i+1})=Y_w(s_i).
$$

We relocate these fronts at each iteration of the two-stream equations. In these six runs the first six returns fit before cutoff, dividing the calculation into seven windows. We fit the signed amplitude and attenuation separately on each window. Quintic interpolation of the integrals on outgoing cuts also stays inside a single window. A quartic quadrature takes four cells at a time on locally uniform subintervals. Within each window the first quarter of the cells cover 9% of the window and the first half cover 35%. The two moving surfaces use adaptive DOP853 integration.

The solver stops within 15 iterations. Both the change in the grid variables and the change in the terminal state must be below $10^{-8}$, with the amplitude change below $10^{-7}$. Different processors can reach those tolerances on different iterations. The verifier checks the stopping errors and compares the physical outputs on both meshes.

## Numerical agreement

For six cases, changing from 64 to 96 cells per window (448 to 672 intervals in each direction) changed $W$ by at most $3.2\times10^{-8}$ and the last-ray scalar excess by less than $1.9\times10^{-11}$. Reconstructing the mass on both families of rays gave maximum absolute differences below $3.5\times10^{-5}$ and $5.4\times10^{-6}$ respectively. The maximum radius discrepancy on the finer mesh was below $4.3\times10^{-10}$. The independent [outgoing calculation](../4096.json) at 4,096 steps agreed with the finer mesh to within $1.9\times10^{-9}$ in scalar excess. These comparisons measure numerical agreement and provide no rigorous error bound on the initial states.

## A comparison that decides the first climb

The following argument adapts the [short-interval estimate](../../HDBLAST_RETURN_FEEDBACK_20261212/rays/edge.md) and [upper bound on friction](../../HDBLAST_RETURN_FEEDBACK_20261212/control.md). It applies to any regular solution with the stated last-ray data and shell constraint. It uses only the post-pulse equations up to the first stop or crest.

Set $t=0$ on receipt of the last ray. Let $V_*=.01272$, $d=.0012$, $X=V+u^2/2$, $e=X+r$, $q=d-\phi$, and $D=1+3H+b^2$. The six calculations on both meshes give

$$
4.699<a_0<4.70,\qquad -.0146<H_0<-.0135,\qquad .000930<\phi_0<d,
\qquad u_0>0,\quad r_0\ge0,\quad e_0<.0132.
$$

For the lower mixture with $\eta=-1$, $2.4\times10^{-5}<X_0-V_*<3\times10^{-5}$. In the other four cases $X_0-V_*<-9\times10^{-7}$. These same input inequalities hold for the two mixtures with both signs and the four tapers 0, 10%, 20%, 40% in the outgoing runs at 2,048 and 4,096 steps.

**Time available.** Until $t=.04$, the first stop or the crest, assume provisionally $4.69\le a\le4.70$ and $-.018\le H\le-.012$. The coupling decreases with $\phi$, so $b^2\le b^2(.000930)<.019$ and $.946\le D<1$. Radiation remains nonnegative since $\dot r=u^2-4Hr$. As $0\le3u^2+4r\le6e$,

$$
\dot e=-H(3u^2+4r)-b^2u^2,\qquad
e\le .0132(4.70/4.69)^6<.0135.
$$

The shell constraint gives

$$
\dot H=-a^{-2}+2e(2+e)-2H^2-(1+e)(3u^2+4r)-b^2u^2 .
$$

The displayed ranges imply $-.08<\dot H<.01$ by retaining the positive $4e$ term for the lower bound. Neither $H$ limit can therefore be reached by $.04$, and $a\ge4.699\exp(-.018\cdot.04)>4.69$. This closes the provisional bounds. On this climb $\dot X=-Du^2$, and the cubic potential gives

$$
200^2q<V'=6V_*\phi q/d^3,\qquad
200^2q^2\le 2(V_*-V)=2V_*(q/d)^2(3-2q/d)\le53000q^2
$$

for $0<q\le q_0<.000270$.

**Positive cases.** Here $u^2\le6\times10^{-5}+53000q^2$. The maximum energy cost up to any point on the climb is

$$
X_0-X=\int_{\phi_0}^{\phi}Du\,d\phi
\le\int_0^{.000270}(.008+231z)\,dz<1.06\times10^{-5}.
$$

Hence $X-V_*>1.3\times10^{-5}$ and $u>\max(.005,200q)$. The field cannot stop on this climb. Splitting at $q=.000025$ gives a time to the crest below $\log(10.8)/200+.005<.018$. At the crest at least $1.3\times10^{-5}$ remains as kinetic energy density.

**Negative cases.** Here $V_*-V\ge V_*-X>9\times10^{-7}$, so $q>5\times10^{-6}$. While rising, $\ddot q=Du+V'\ge 200^2q$. Integrate backwards from any time $t$ on the first climb. The reversed initial slope is $u(t)\ge0$, giving $q_0\ge q(t)\cosh(200t)$. Since $q_0/q(t)<54$ and $\cosh(4.8)>54$, the field must stop before $t=.024$. At that point $\dot u=-V'<0$, so it reverses. Both timing bounds fit inside $.04$.

These implications are conditional on the numerical inputs. The bounds address the first ascent only. Any later expansion or second attempt needs separate evolution.

## Reproduction

From this folder run `python -I -B check.py --research ../.. --output /tmp/echo-rays.json`. The default runs both meshes. The optional `--cells 96` selects the finer one. The script checks the premises above on its own states. To check them on the outgoing solver's archived states too, run this block from the same folder.

```python
import json
from pathlib import Path
import runpy

rays = runpy.run_path("check.py")
verify_tail = rays["verify_tail"]
for level in (2048, 4096):
    selected = {}
    for row in json.loads(Path(f"../{level}.json").read_text()):
        if row["f"] in (rays["NEG"], rays["POS"]) and abs(row["eta"]) == 1:
            verify_tail(row)
            selected[row["f"], row["eta"], row["tail"]["taper"]] = True
    assert len(selected) == 16
```
