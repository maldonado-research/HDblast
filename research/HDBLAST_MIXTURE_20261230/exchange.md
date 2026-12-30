# Which side pays for the returning particles?

[Results](exchange.csv) · [Check](exchange.py) · [Wall action](../HDBLAST_SURFACE_FIELD_20261228/action.md) · [Local stress](../HDBLAST_SUPPLY_20261230/stress.md)

**Energy flows from the receiver into the gap at 5,083 of 5,732 saved events.** If the stiff component stays at rest against the wall, the particle boundary must supply every bit of this return in excess of the incident power. An elastic gas boundary can instead fit each event by letting the stiff component exchange energy with the wall.

In the instantaneous receiver frame let $u$ be particle normal velocity, positive toward larger radius from the gap to the receiver. Write $j=-T(U,n)$ for one-face energy flux into the receiver. With matched wall density and pressure, the two-sided energy equation and one-gap mass equation require

$$
 \dot\rho+3k(\rho+p_{\rm wall})=2j,\qquad
 \dot m=-4R^4[(9/8+\rho)j+kP].
$$

Here $P$ is total bulk normal pressure. Matching $j,P$ suffices for these source terms. The original scalar boundary also imposes a phase-sensitive trace equation and internal torque. A particle model needs its own wall dynamics.

## Why the fit cannot cover the entire launch

The [empty receiver](../HDBLAST_SUPPLY_20261230/checks.md) starts with common scalar trace $\Phi=0$ and proper velocity $v=\dot\Phi=0$. Write $b=n\Phi$ for the derivative along the normal pointing from the gap toward the receiver. The incoming characteristic is $S=v-b$ and $j=-v\cdot b$. On a regular compact launch interval the [wall action](../HDBLAST_SURFACE_FIELD_20261228/action.md) and [implemented forces](../HDBLAST_SUPPLY_20261230/bulk.py) give

$$
 \dot\Phi=v,\qquad
 \dot v=-b/Z-3kv-\Omega^2\Phi+f,\qquad |f|\le C|\Phi|.
$$

Here $Z=0.05$ and $\Omega^2$ has entries $64+\lambda_j/R^2$ with $\lambda_j=63,35$. The [loading force](../HDBLAST_SUPPLY_20261230/reservoir.md) is proportional to $|\Phi|^4\Phi$ with bounded coefficient. The direct drive vanishes near zero and its force elsewhere is proportional to $\Phi$ with bounded coefficient.

Let $A\ge0$ be the bulk angular gradient square. If the common tangential pressure $t=(|v|^2-|b|^2)/2-A/6$ were nonnegative throughout, then $|b|\le|v|$. Differentiating $Y=|v|^2+|\Phi|^2$ and bounding every mixed term with $2|v||\Phi|\le Y$ gives $\dot Y\le C'Y$ with finite $C'$. Since $Y(0)=0$, integrating $d(e^{-C'\tau}Y)/d\tau\le0$ forces $Y=b=0$ throughout.

**Every nontrivial regular launch from this empty state therefore includes negative bulk tangential pressure**, and hence negative trace $L=3t-A$. In any orthonormal frame a nonnegative particle distribution has nonnegative diagonal spatial stresses, including for massive particles. A positive stiff fluid also has nonnegative spatial stresses at any velocity. No such mixture can reproduce the full bulk stress from the empty start. This result concerns the original wave solution. It leaves open matching the later positive interval, matching only radial data, changing the wall preparation or adding a sector capable of tension. The localized wall tension and cosmological term are excluded throughout.

### A resolved negative interval

The [six launch histories](early.csv) have their most negative sampled $t$ before the direct drive activates. The three drive choices share the same early pulse to the precision shown.

| Grid | Radius | Proper time | Tangential pressure | Pressure divided by bulk energy density |
|---|---:|---:|---:|---:|
| Pilot | 2.100041 | 0.070374 | −0.0008373353 | −0.34764 |
| Mesh | 2.099792 | 0.070197 | −0.0008373382 | −0.34917 |

We searched all saved nodes before the clock reached 0.640 using signed pressure. We divided by $E$ only at the minimum, where $E>0.002$. In the additional interval $2.025\le R\le2.20$ chosen after inspecting the pulse, all 350 Pilot and 701 Mesh samples per drive have $t<-0.00022$ and $E>0.00024$. The sign turns positive near $R=2.221$ on both grids.

To reproduce, run **python3 -IB early.py CACHE** with NumPy and the Pilot and Mesh [launch cache](../HDBLAST_SUPPLY_20261230/checks.md). Append **--write** to regenerate the table. After subtracting the quantum and reservoir terms from the wall density and pressure, call the remainder $r,w$. The wall action gives $t=(r+w)/(2Z)-E$. The [script](early.py) evaluates $E$ from the two characteristics and $P$, and cross-checks $t$ using $(5w-r)/(4Z)+96|\Phi|^2-P$. The second reconstruction also works for earlier 35-column caches. Their agreement checks the algebra on shared inputs. Pairing Pilot nodes through $R=2.22$ with every second Mesh node at the same emitter time gives pressure differences below $3\times10^{-11}$. The separately sampled minima differ by less than $3\times10^{-9}$. Spatial and time steps change together. Two grids cannot establish a convergence rate or bound the continuum error.

## A sharp return bound at minimum stiff energy

Set $s=(P+3t-E)/3$ with $t$ the common tangential pressure. A stiff component at rest supplies density and all pressures $s$ with zero flux. The gas must supply $e=E-s$, $p=P-s$ and flux $j$. For nonnegative gas energy measure $d\epsilon$ put $F_+=\int_{u>0}u\,d\epsilon$ and $F_-=-\int_{u<0}u\,d\epsilon$. Then

$$
 F_+-F_-=j,\qquad
 p=\int u^2d\epsilon\le Q=F_++F_-\le\sqrt{ep}.
$$

The bounds follow from $|u|\le1$ and Cauchy–Schwarz. Here $|j|<p<e$. The lower endpoint uses energies $(p\pm j)/2$ at $u=\pm1$ and $e-p$ at $u=0$. The upper endpoint uses $u=\pm c$, $c=\sqrt{p/e}$ and energies $(e\pm j/c)/2$. Uniform tangential directions give the required angular stresses. For $j<0$ the smallest possible ratio of returned to incident power is therefore

$$
 \frac{F_-}{F_+}\ge\frac{\sqrt{ep}-j}{\sqrt{ep}+j}.
$$

| Mesh drive | Events with net return | Radius of largest bound | Required ratio there |
|---|---:|---:|---:|
| Off | 1,197 of 1,273 | 4.35083 | >1.985 |
| Centered | 1,127 of 1,273 | 4.38411 | >2.17008 |
| Offset | 1,065 of 1,275 | 4.42735 | >1.858 |

Each run changes sign once in the samples. A constant aggregate energy albedo $F_-/F_+$ fails. Even with species, angle or frequency dependence, instantaneous elastic reflection or partial absorption without a source gives $F_-\le F_+$. A wall can return previously stored energy. Species with different gains may also give a variable aggregate ratio. Wall-frame kinetic power differs from particle number flux and from power in a remote frame.

The scalar characteristic split uses **incoming** and **returned** divided by four on one face. The difference agrees with $j$ to numerical precision. The largest possible $Q$ is below 36.97% of the sum of those scalar powers at every sample. Thus requiring those *separate* powers in addition to local stress fails. The individual characteristic powers require a field-specific measurement. The junction uses their difference.

## Where the obstruction moves

With radial stiff speed $v$, its rest density is still $s$ by the trace. Let it carry all $j$. Its wall-frame density and normal pressure are $X=\sqrt{s^2+j^2}$ and $v=j/(X+s)$. All samples have $X<P$. Equal-energy cones at $u=\pm\sqrt{(P-X)/(E-X)}$ give an elastic gas match with zero net power. The additional stiff energy $(X-s)/E$ stays below 0.007342 and $|v|<0.07223$. This fit requires the wall to exchange energy with the stiff sector. Separate conservation in the open gap does not prescribe these boundary currents. A reflecting boundary for both sectors would give $j=0$.

## An independent charge requirement

Across the [full launch and release intervals](../HDBLAST_SUPPLY_20261230/current.md), suppose the gas carries all energy and internal charge across the wall at a single fixed signed charge per unit wall-frame energy. Then the ratio $10^{-4}\,\text{charge\_flux}/(\text{incoming}-\text{returned})$ in [current.csv](../HDBLAST_SUPPLY_20261230/current.csv) must equal that same ratio. Both fluxes count two faces. The required ratio lies in 0.0444–0.0492 during launch and 0.1941–0.2153 during release. This excludes a constant ratio under those assumptions. Fixed particle charge alone allows the ratio to change with particle energy. Other carriers can share the current.

Run **python3 -IB exchange.py** and append **--write** to regenerate the table. The checks use exact fractions for the stated threshold comparisons on the saved decimals. The summary includes rounded square roots. This tests boundary requirements at sampled events and two integrated balances. It provides no transport solution between them.
