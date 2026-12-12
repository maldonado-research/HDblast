# When is a return to expansion impossible?

**A contracting shell can run out of possible turning radii before it reaches the familiar radius $a=\sqrt{2\mu}$.** The radiation already made on the shell matters. During contraction it can only become denser under the assumed heating law. At each instant we can ask whether *any* smaller radius could still have zero expansion rate, even under the most favorable allowed continuation of the energy balances.

## Assumptions and equations

Use the homogeneous, neutral, mirror-symmetric closed shell after the last incident ray, with critical tension and the project's dimensionless normalization. Time is shell proper time. Assume a regular solution with $a>0$, $H=\dot a/a<0$, gap mass $\mu>0$, and nonnegative power density $L$ lost by the shell to the bulk. Write $e,p$ for total material density and pressure above tension and $r\ge0$ for the radiation density. Define

$$
W=e-r\ge0,\qquad N=e+p-4r/3\ge0,\qquad
q=\dot r+4Hr\ge0 .
$$

Here $W$ denotes density other than radiation, distinct from the integrated incident energy in the launch files. For the [delayed response](material.md), $W=V+(u^2+x^2)/2$, $N=u^2+2x^2/3$ and $q=\lambda x^2$. The instantaneous control has $x=0$ and $q=u^2$. We count only $r$ as irreversibly retained radiation, since the intermediate amplitude can return energy to the scalar. The [post-pulse equations](evolve.py) give

$$
H^2=e(2+e)+\mu/a^4-a^{-2},\qquad
\dot H=a^{-2}-2\mu/a^4-3(1+e)(e+p)-L,
$$

$$
\dot e=-3H(e+p)-L,\qquad
\dot\mu=2a^4(1+e-H)L.
$$

The results below hold only while these assumptions persist. A new incoming wave, reabsorption of heat or a change in the junction law would require another test.

## Two simpler checks

**Radius.** If $a^2\le2\mu$ during contraction, $\dot H\le0$. The radius decreases and the mass cannot decrease, so this inequality persists and the shell cannot turn. See the [earlier scalar test](https://github.com/maldonado-research/HDblast/blob/4344c650150e3ca2e19ca4e362d492666f61ad86/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/scalar/README.md) and the [finite-response test in the Unified Theory of Everything project](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7377d2ee166741770a973c25098d5c14d5720b13/checkpoint_2026_12_12/compression/TESTS.md).

**Density and gap mass.** Complete the square and define $C$ so that the numerical field `margin` is $-C$.

$$
H^2=C+\mu\left(a^{-2}-\frac{1}{2\mu}\right)^2,\qquad
C=e(2+e)-\frac{1}{4\mu}.
$$

Up to the radius boundary, $a^2\ge2\mu$, so

$$
\dot C=-6H(1+e)(e+p)+
2L\left[\frac{a^4}{4\mu^2}(1+e-H)-(1+e)\right]\ge0 .
$$

Once $C>0$, the square prevents $H$ from reaching zero before the radius boundary, and the radius test applies thereafter. The numerical integrals `scalar_cost`, `fluid_cost` and `leak_cost` split this derivative into the terms from $u^2$, $(2x^2+4r)/3$ and $L$. This extends the [fixed-mass density ceiling](https://github.com/maldonado-research/HDblast/blob/4344c650150e3ca2e19ca4e362d492666f61ad86/research/HDBLAST_PULSE_STORAGE_20261212/bounds/README.md) to the specified escape law. It needs only $e+p\ge0$ and $e\ge0$ for the matter.

## Keeping the radiation already produced

The [fixed vacuum and radiation potential](https://github.com/maldonado-research/HDblast/blob/4344c650150e3ca2e19ca4e362d492666f61ad86/research/HDBLAST_SOURCE_MOTION_TURNAROUND_20261210/moving/README.md) and the [comparison between the crest and a proposed turn](https://github.com/maldonado-research/HDblast/blob/4344c650150e3ca2e19ca4e362d492666f61ad86/research/HDBLAST_COHERENT_RETURN_20261212/general.md#L140-L151) supply the ingredients. Here we keep the radiation square and minimize over **all remaining radii** at each contracting state, without requiring a crest.

Let $k=a^{-2}$, $B=a^4r$. For a candidate squared radius $z\le a^2$, set $d=1/z\ge k$ and $Y=W+B d^2$. The candidate expression and its rescaling are

$$
G(z)=\mu+z^2Y(2+Y)-z,\qquad
F(d)=G(z)/z^2
=W(2+W)-d+[\mu+2(1+W)B]d^2+B^2d^4 .
$$

At the current radius $F(k)=H^2$. At a fixed candidate $d$, until the shell reaches it,

$$
\dot Y=-L-3HN+(a^4 d^2-1)q,
$$

$$
\dot F(d)=
2L\big[(a^4d^2-1)(1+W)-a^4 d^2 H\big]
+2(1+Y)\big[-3HN+(a^4 d^2-1)q\big]\ge0 .
$$

The factors are nonnegative because $a^4d^2\ge1$ and $H<0$. Define the recorded `floor` by

$$
m_F=\min_{d\ge k} F(d).
$$

During contraction the domain shrinks and each still-eligible value is nondecreasing. Thus $m_F$ is nondecreasing. If it becomes positive, no possible future radius can give $H=0$. Indeed, $H^2$ at any later time before a turn is at least this earlier floor. A negative value leaves the outcome open. Because $Y\ge e$, $F(d)\ge C+\mu(d-1/(2\mu))^2$, so $m_F\ge C$. If $a^2\le2\mu$, the minimum is already at $k$ and equals $H^2$. This single test therefore covers both simpler exclusions.

**Finding the minimum.** The derivative $F'(d)=2d[\mu+2B(1+W+B d^2)]-1$ is strictly increasing. If $F'(k)\ge0$, choose $k$. Otherwise take the unique zero in $(k,1/\mu)$, since $F'(1/\mu)\ge1$. No radius grid is needed.

**Equality in exact arithmetic.** Even $m_F=0$ at a strictly contracting state excludes a finite first zero of $H$ for a regular continuation. The unique minimizer $d_*$ must exceed $k$, since $F(k)>0$. A first zero would have to occur at $d_*$ and require $F(d_*)$ to remain exactly zero all the way there. The derivative formula forces $L=N=q=0$ before arrival. Hence $W,B,\mu$ stay fixed. The polynomial then has a double zero at $d_*$, and the time integral $\int_k^{d_*} [2d\sqrt{F(d)}]^{-1}\,dd$ diverges. The numerical calculations locate crossings and check strict signs later. They do not certify an exact equality or give a rigorous error bound for the incoming pulse.
