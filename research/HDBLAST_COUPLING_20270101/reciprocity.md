# What must a reciprocal receiver send back?

[Source and wall equations](https://github.com/maldonado-research/HDblast/blob/23c7ddc689e03138950bdf55bbd9e502b4a18e25/research/HDBLAST_PULSE_SOURCE_20270101/source/README.md) · [Algebra checks](reciprocity.py) · [Biased junction](junction.md) · [Programmed receiver](schedule.md)

**If an incident wave can push the field, motion of the field can radiate back into the same channel.** This follows from reciprocity for the linear, instantaneous junction below. Matching the receiver with the field held still removes the direct reflection. It leaves a sharp upper bound on the drive and an unavoidable return from motion.

In the slower source example the incident power per proper wall area, summed over both faces, is $l^2$. The prescribed force from the interaction is $2\sqrt{10}\,l-10.05v$, where $v=\dot\phi$. Even with all that drag available to a reciprocal junction, the minimum power fraction returned at $v=0$ would be $(199/201)^2$, **about 98.02%**. The intended wall accepts the entire pulse.

## What is assumed

Work locally in wall proper time. Let $a,b$ be real incident and outgoing bulk wave vectors with powers $\|a\|^2,\|b\|^2$. Each outgoing port is paired with the reverse of its incident port. The components can include both faces, polarizations and other independent channels. Use the effort and inward flow convention $e=a+b$, $j=a-b$, so $e^Tj$ is power entering the junction. At the field port the inward flow is $v$ and the effort is $-F$, where $F$ is the force exerted on the field.

Use a linear Markov model in which the junction responds only to the present waves and velocity. It has no stored energy, auxiliary drive or incident wave from its absorbing bath. Hold any external parameters fixed when comparing inputs. Write
$$
 b=R a+d v,\qquad F=C^T a-gv,\qquad
 Q=\|a\|^2-\|b\|^2-Fv\ge0.
$$
Here $R$ denotes a scattering matrix and $Q$ is power deposited in the wall bath. Passivity holds for arbitrary signed port data. In particular, $a=0$ gives $g\ge\|d\|^2$. The potential force and cosmological dilution $3Hv$ belong to the field dynamics and give no allowance in $g$.

Assume ordinary reciprocal effort and flow ports. For any two experiments the bilinear work identity is
$$
 e_1^T j_2-F_1 v_2=e_2^T j_1-F_2 v_1.
$$
Matched bath terminations preserve this identity since their contributions are symmetric under exchange. Substitution gives
$$
 2(b_1^T a_2-a_1^T b_2)=F_1 v_2-F_2 v_1
 \quad\Longleftrightarrow\quad
 R=R^T,\qquad d=-C/2 .
$$
The minus sign uses the effort convention above. Defining the outgoing amplitude with the opposite sign also reverses the signed reflection used below. Symmetry of the bulk matrix alone would leave $d$ undetermined.

## The bound and the two different returns

For a prepared real unit vector $u$ take $a=lu$ and put
$$
 c=C^Tu,\qquad \beta=u^TRu,\qquad \mathcal R=\|Ru\|^2.
$$
At rest $\mathcal R$ is the fraction of incident power sent to **all** bulk outputs, including any transmission to the other face. The signed amplitude $\beta$ refers to the reverse of the prepared mode. Passivity at rest implies $|\beta|\le\sqrt{\mathcal R}\le1$. Projecting the outgoing wave onto this mode gives
$$
 u^Tb=\beta l-\tfrac12 c v,\qquad
 0\le Q\le (1-\beta^2)l^2-(1-\beta)c l v+(g-c^2/4)v^2 .
$$
For $-1<\beta<1$ minimize the right side at $l=cv/[2(1+\beta)]$. At $\beta=-1$ the mixed term requires $c=0$. At $\beta=1$ the velocity term alone suffices. Thus
$$
 \boxed{c^2\le 2g(1+\beta)\le 2g(1+\sqrt{\mathcal R})}.
$$
For $g>0$ the least allowed direct power fraction at given $|c|\le2\sqrt g$ is $[\max(0,c^2/(2g)-1)]^2$. The construction below attains it. For $g=0$ the drive vanishes.

* **At rest**, zero direct return gives $|c|\le\sqrt{2g}$.
* **With no wave arriving**, the bulk receives $\|C\|^2v^2/4\ge c^2v^2/4$. For zero bulk output at every $l,v$ in this experiment, one needs $Ru=0$ and $C=0$. The wall can still dissipate $gv^2$.
* **During overlap**, the two amplitudes can cancel. Adding their powers separately would miss the interference term. Complete cancellation needs $\beta l=cv/2$ as well as cancellation in every orthogonal channel.

Could the return vanish just along the chosen trajectory? Initially $l=A t+O(t^2)$ with $A>0$ from the sine ramp and regular clocks. The field starts at rest at a potential minimum, giving $v=c A t^2/2+O(t^3)$. For fixed coefficients, cancellation at order $t$ first forces $\beta=0$. The returning amplitude then starts at $-c^2 A t^2/4$, so cancellation also requires $c=0$. If the coefficients can change, a [schedule for a known pulse and velocity](schedule.md) can reproduce the target force with zero bulk return along that history. It needs up to $2\gamma$ in coupling drag.

## A sharp reciprocal construction

One bulk mode and one bath mode suffice. Let $z=(l,h)^T$ include a test wave $h$ from the bath. Put
$$
 n=\begin{pmatrix}\sqrt{(1+\beta)/2}\\ \sqrt{(1-\beta)/2}\end{pmatrix},
 \qquad S=2nn^T-I,\qquad
 y=Sz-k n v,\qquad F=2k n^Tz-k^2v .
$$
$S$ is symmetric and orthogonal and $Sn=n$. These identities give reciprocity and $\|z\|^2-\|y\|^2=Fv$ for every $z,v$. Terminate the bath with $h=0$. The bulk output is $\beta l-k n_1 v$ and the bath receives
$$
 y_2^2=\left(\sqrt{1-\beta^2}\,l-k n_2 v\right)^2 .
$$
With $k^2=g$ the drive $c=2k n_1$ attains the bound, including the endpoints. Smaller drives follow by reducing $|k|$ and adding independent drag $g-k^2$ that heats the bath. For $\beta=0$ and maximal drive, motion alone sends half its dissipated power into the bulk and half into the bath.

### Arbitrarily many ports

There is also an exact test for a specified real symmetric $R$. In its orthonormal eigenbasis let $s_i$ be the eigenvalues and $C_i$ the drive components. Passivity at $v=0$ requires $|s_i|\le1$. A mode with $s_i=-1$ requires $C_i=0$ by the same mixed-term argument. For all remaining modes completing the squares gives
$$
 Q=\sum_{s_i>-1}(1-s_i^2)
 \left(a_i-\frac{C_i v}{2(1+s_i)}\right)^2+
 \left[g-\sum_{s_i>-1}\frac{C_i^2}{2(1+s_i)}\right]v^2.
$$
Nonnegativity of the bracket is necessary and sufficient since all the squares can vanish together. This includes $s_i=1$. Use the construction separately for each $s_i>-1$ with $k_i=C_i/\sqrt{2(1+s_i)}$ and send the remaining drag to an independent bath. The $s_i=-1$ modes simply reverse sign. Summing the forces gives the desired junction. Weighted Cauchy–Schwarz recovers the bound on $c$, with equality attainable for fixed $R$ and $\beta>-1$ by taking $C=\sqrt{2g/(1+\beta)}(I+R)u$.

### The phase of the two faces

For equal in-phase faces $u=(1,1)^T/\sqrt2$. If the junction is invariant under face exchange and the field is even, $C$ is parallel to $u$. Equal and opposite amplitudes then deliver the same incident power and zero drive. A matrix that swaps the faces has zero diagonal reflection and $\beta=1$ in the even mode. It returns the entire direct power to the bulk.

Independent random signs with zero mean give zero mean linear drive at fixed coefficients, though force fluctuations can still do work. A dust flux supplies no signed amplitude by itself.

## Implications for the slower source

The target coefficient is $c=2\eta\sqrt\gamma$, with $\gamma=10$ and additional drag $\Gamma=0.05$. There are two distinct tests.

| Drag available to the junction | Maximum $\eta$ with zero direct return | Minimum $\beta$ at $\eta=1$ | Minimum direct power fraction at $\eta=1$ |
|---|---:|---:|---:|
| $g=\gamma$ with independent bath loss $\Gamma v^2$ | $1/\sqrt2$ | 1 | 1 |
| $g=\gamma+\Gamma$ with the drag freely reassigned | $\sqrt{10.05/20}$ | $199/201$ | $(199/201)^2$ |

In the second row one must count $\Gamma$ only once. At $\eta=1$ either row requires a return of at least $10v^2$ with no input. At most $0.05v^2$ then heats the wall, including any separate loss. The original bath would receive $10.05v^2$.

With a return the net energy source for the wall becomes $l^2-\|b\|^2$. A trajectory computed assuming complete absorption cannot be reused by simply reducing $\eta$. These local results leave the propagation and gravity of the returning wave open. They apply to instantaneous reciprocal ports with a silent bath. A biased device, a junction with memory, nonlinear rectification or a populated bath requires its own response and energy balance.

Run `python3 -IB reciprocity.py` with the Python standard library to check the power identities, reciprocal work, endpoint cases, two-face examples and numerical bounds.
