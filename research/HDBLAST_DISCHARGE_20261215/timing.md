# Does the order of reheating matter?

[Study guide](README.md) · [Thermodynamic variables](charge.md) · [Results](floors.csv)

The earlier entropy test pooled the coherent field and the hidden fluid into a single energy budget. That comparison lets the field help transfer heat from cold to hot. Here we ask what happens if part or all of the field simply decays into ordinary radiation. The distinction matters because once energy is thermalized it has already created entropy.

## Conditions for the transfer

Adopt the [short exit and scaled variables](charge.md). Start with hidden energy $\beta$, entropy $S$, charge $U$ and coherent energy $1-\beta$. Let $y$ be cumulative field energy thermalized independently in the visible gas, $w$ cumulative field energy supplied as work to the joint transfer, and $x=\beta-b$ the net energy drawn from the hidden fluid. Then

$$
 v=x+w+y,\qquad y,w\ \text{nondecreasing},\qquad
 0\le w\le W\le1-\beta,\qquad w_f+y_f=1-\beta .
$$

Take continuous, piecewise smooth histories, allowing backflow in $x$. Independent deposition $dy$ into a thermal gas with entropy $P(v)=\gamma v^{3/4}$ generates $P'(v)dy$ of entropy. Require the other transfer channel, which includes any chemical work, to have nonnegative entropy production on its own. In differential form

$$
 d(s+P(v))\ \ge\ P'(v)\,dy .
$$

This separate channel condition is essential. It is stronger than requiring only total entropy to increase. A microscopic process with correlated transfers must determine which energy counts as independent. We exclude outside reservoirs, subsequent heating epochs and changes in degrees of freedom during the exit. Integrals starting at $v=0$ are understood by limits.

## 1. A schedule-independent restriction

Suppose the hidden energy first reaches $h<\beta$. Until then $x+w\le X=\beta-h+W$. Because $P'$ decreases and $y$ cannot decrease,

$$
 s+P(v)-S\ge\int P'(v)\,dy\ge P(X+y)-P(X).
$$

Using $v\le X+y$ at the crossing and $s\le h^{3/4}$ gives

$$
 h^{3/4}+P(\beta-h+W)\ge S.
$$

The proof permits backflow and arbitrary interleaving. Even adding temporary charge cannot circumvent this inequality within the assumed state space.

**All scalar energy dissipated independently.** Set $W=0$ and $r_b=h/\beta$. Then
$r_b^{3/4}+\gamma(1-r_b)^{3/4}\ge(1+2t_e)^{-3/4}$.
For $C\ge1000$ the largest possible $\gamma$ is about .124513. Even in the formal favorable limit $t_e\to1$, the smaller root gives $r_b\ge.2343050$. Thus for $\beta\ge.195$,

$$
 \boxed{\Delta N_{\rm eff}\ge.13682.}
$$

Restricting to $t_e\le.51$, which covers all 40 high-drag histories, strengthens this to .24360. The first result allows the extremal limit only to relax the inequality. Neither bound should be carried over to a different equation of state.

**Thermalize the whole scalar first.** This creates entropy $P(1-\beta)$ before the fluid helps. With free discharge the endpoint requires
$h^{3/4}+P(1-h)\ge S+P(1-\beta)$.
This option is even more restrictive. The [table](floors.csv) compares both orders to the isolated-fluid case.

## 2. Small correction at first thermal contact

For the rest of this note require $0\le Q\le U$ throughout. A cold empty visible sector inevitably acquires some entropy. Find the contact state $s_c,v_c$ by

$$
 b(s_c,U)+v_c=\beta,\qquad
 T_h(s_c,U)=T_v(v_c),\qquad
 \Sigma_c=s_c+P(v_c).
$$

Here $v_c=\gamma^4 s_c^{4/3}[1-(U/s_c)^2]^4$. This root is unique between $U$ and $S$ by monotonicity. At first crossing of $x+w=v_c$, hidden energy is at least $\beta-v_c$ and $Q\le U$, hence $s\ge s_c$. Denote independent heating there by $y_c$. For a later target with $\beta-h\ge v_c$, repeat the integral argument beginning at this first crossing. It gives

$$
 s+P(X)\ge s_c+P(v_c+y_c)+P(X)-P(X+y_c)\ge\Sigma_c .
$$

The second step follows by concavity. Thus the bound uses $\Sigma_c$ instead of $S$. Initial contact usually changes the answer only in the fifth decimal place in the high-charge examples. Retaining it lets us test the limiting path below. If a desired reduction is smaller than $v_c$, direct thermal contact already achieves the target.

Solving for the required work gives, with $[a]_+=\max(0,a)$,

$$
 \boxed{W_{\min}=\left[\left(\frac{[\Sigma_c-h^{3/4}]_+}{\gamma}\right)^{4/3}-(\beta-h)\right]_+.}
$$

This is a fraction of total energy. Divide by $1-\beta$ for the fraction of the original scalar energy reported in [targets.csv](targets.csv). A value above one after division rules out the target. We set the requirement to zero if the isolated bath already passes. The **passive** and **coupled** columns in [floors.csv](floors.csv) use the smaller root of $h^{3/4}+P(\beta+W-h)=\Sigma_c$ for $W=0$ and $1-\beta$ respectively, or zero if full conversion is allowed.

## 3. A path that tests the bound locally

The following is a thermodynamic construction. It specifies successive states and energy transfers, without assuming a reaction rate or claiming that the universe realizes a refrigerator. A real interaction must supply the work, allow net charge loss, equilibrate rapidly enough and respect its own conservation laws.

1. **Ordinary heat exchange.** Hold $Q=U$ and $y=w=0$. Increase $v$ to $v_c$ by heat from the warmer hidden fluid. The total entropy derivative is $1/T_v-1/T_h\ge0$.
2. **Discharge.** Keep $y=w=0$ and choose $0<\lambda\le1$. Follow
   $s(v)=s_c-\lambda[P(v)-P(v_c)]$ and $b=\beta-v$.
   Reconstruct $Q^2=(b-s^{4/3})s^{2/3}/2$ until it first vanishes. Lost charge supplies chemical work while visible radiation gets hotter.
3. **Work from the coherent field.** Continue the same $s(v)$ with $Q=0$ and $b=s^{4/3}$. Now $dw/dv=1-\lambda T_h/T_v>0$. Stop when the target is attained, the field budget is exhausted or the hidden fluid is depleted. Independently thermalize the unused scalar into the visible gas. If the discharge alone suffices for the target, omit this third transfer and deposit the scalar directly.

After contact the entropy produced by the joint transfer is $(1-\lambda)dP(v)$. Thus $\lambda$ describes a ratio of entropy changes, distinct from a measured conversion efficiency. The ideal $\lambda=1$ trajectory attains the work bound in the reversible limit for the rows tested. For a target requiring work, the minimum $\lambda$ within this family is

$$
 \lambda_{\min}=\frac{s_c-h^{3/4}}{P(1-h)-P(v_c)} .
$$

The table also evaluates $\lambda=.90$. For example at initial charge .55 this particular loss prevents all five high-drag histories from reaching .10 even with all field energy available. At .60 they can meet .10 in this construction using 79.31–80.91% of the scalar energy as work.

### Why the path stays physical in the tests

During discharge, $s\ge\Sigma_c-P(\beta)>0$ for the input rows. Their values satisfy $\beta/[\Sigma_c-P(\beta)]^{4/3}<3$, sufficient for $q^2<1$. The difference $\beta-v-s(v)^{4/3}$ is positive at contact and negative at $v=\beta$, with strictly decreasing derivative. It has a unique zero in between.

The hidden temperature can be written $T_h=(2/3)(3s^{1/3}-b/s)$. At fixed $b$ it increases with $s$, hence along discharge $dT_h/dv\le2/(3s)$. At any equality of temperatures,
$dT_v/dv=1/[3\gamma^4 s(1-q^2)^3]>2/(3s)$ for our $\gamma^4<1/2$.
The visible fluid becomes hotter just after contact and stays hotter. Then

$$
 \frac{d Q^2}{dv}=-\frac{s^{2/3}}{2}\left(1-\lambda\frac{T_h}{T_v}\right)\le0 .
$$

Using $Q^2$ avoids dividing by zero at full discharge. The path parameter is energy, not time. A smooth time evolution could slow down at the end of discharge. Once neutral, the hidden temperature falls as visible temperature rises. [Replay](replay.cjs) samples both segments, checks energy, entropy and monotonicity, and substitutes the required work back into the original entropy constraint.

## What the calculation leaves open

A reaction that creates equal positive and negative charges may heat particles while leaving the net charge unchanged. A decay width into visible particles by itself accounts for $y$, without demonstrating a nonzero $w$. A concrete next test is to compute the separate energy and charge currents from one microscopic interaction, then test whether the resulting trajectory enters the allowed region before expansion dilutes the source. A finite-duration exit with significant scalar pressure requires a new calculation of the energy budget.
