# Signed radial impulses on an expanding shell

**Result.** A single pulse at radius 4 leaves a radiation density of approximately $0.001918075815111$ at radius 6. It attains the upper bound for any finite sequence of admissible radial pulses in this example. A separate deterministic test of 64,810 histories includes reflection, emission, mixed fluences and repeated reversals of the net flux.

## Model and bound

Use a symmetric two-sided shell with unit tension, fixed potential $V=1/8$ and $c=1+V$. Initially $a_0=2$, $R_0=0$ and the mass on each side is $\mu_0=8$. Between impulses the mass $\mu$ and $X=a^4R$ are constant. The expanding branch satisfies

$$
 H^2=(c+R)^2-1-a^{-2}+\mu/a^4,\qquad H>0.
$$

Let $I,O\ge0$ denote the incident and outgoing **energy fluences per face**. At a fixed radius put $z=2(I-O)$ and $p=2(I+O)$. The new state has $R'=R+z$, $H'=H-p$, and $\mu'$ determined by the same constraint. Require nonnegative mass and radiation on both sides of every jump and positive expansion throughout. This is a local prescription for radial pulses. It does not specify their production or propagation through the bulk.

Let $m$ be the minimum of the unforced expansion rate $H_0(a)$ on $[a_0,a_f]$ with $a_f=6$. Since

$$
 H_0(a)^2=c^2-1-a^{-2}+\mu_0/a^4,
$$

the minimizing radius is $b=\sqrt{2\mu_0}$ clipped to the interval. Here $b=4$ and $m=\sqrt{15}/8$. Define

$$
 J=\mu+2(c+m)X.
$$

It starts at $\mu_0$ and is constant during free expansion. Two identities show that $J\le\mu_0$ survives a jump.

1. If $H'+R'\le m$, the constraint gives
   $$
   J'-\mu_0=a^4\big[H'^2-(m-R')^2+m^2-H_0(a)^2\big]\le0.
   $$
2. If $H'+R'>m$, subtraction of the two constraints gives
   $$
   J'-J=-4a^4\big[I(H'+R'-m)+O(H-R+m)\big]\le0.
   $$
   Indeed $H^2-R^2=c^2-1-a^{-2}+2cR+\mu/a^4\ge1/64$ here.

Thus an increase in $J$ while below the ceiling would still respect the bound. The argument only compares states at the faces of each jump, including jumps with simultaneous incidence and emission. It follows by induction and $\mu_f\ge0$ that

$$
 R_f\le \frac{\mu_0}{2a_f^4(c+m)}.
$$

Waiting until $b$, then taking $O=0$ and $I=\mu_0/[4b^4(c+m)]\simeq0.004855129407$, gives $\mu'=0$ and $H'=m-2I>0$. Free expansion to 6 attains equality. Pure incident pulses at the same radius can be split into successive parts without affecting this result.

## Deterministic test

Run `python3 -I -B audit.py` in this directory. The [program](audit.py) uses Python's standard library and evaluates every branch of the following finite grid. The proof above covers unsampled histories.

At each of $a=2,3,4,5,6$, first reconstruct the expanding rate from $X$ and $\mu$. A pure absorption jump can add at most $z_*=\mu/[2a^4(c+R+H)]$ to $R$. Try

$$
 z\in\{-R,-R/2,0,z_*/4,z_*/2,z_*\},
$$

omitting duplicate zero choices. At each $z$ use the least permitted normal impulse $p=|z|$ and, if different, the midpoint between this and
$$
 p_{\max}=H-\sqrt{(c+R+z)^2-1-a^{-2}}.
$$
At zero net transfer also try $p_{\max}$ itself. Recover the two fluences as $(p+z)/4$ and $(p-z)/4$. The mass is recomputed from the post-jump constraint. Every transition is cross-checked against
$$
 \mu'-\mu=a^4\big[p^2-z^2-2Hp-2(c+R)z\big].
$$
As an additional check the program tests the minimum mass along the linear interpolation of $H,R$ through the pulse. Substituting $tp,tz$ for $p,z$ gives a quadratic in $0\le t\le1$. Between pulses $H^2\ge1/64$ on this interval of radii.

| Histories | Count | Largest sampled $R_f$ |
|---|---:|---:|
| All | 64,810 | 0.001918075815111 |
| At least two nonzero pulses | 64,774 | 0.001915589839010 |
| At least one net emission | 53,924 | 0.001767580546765 |
| At least one pure emission | 33,160 | 0.001767580546765 |
| At least one reflection with $I=O>0$ | 32,704 | 0.001672622937261 |
| Both fluences positive and unequal in a pulse | 57,908 | 0.001785635445550 |
| At least two reversals of nonzero net transfer | 34,996 | 0.001767580546765 |

Rows overlap. The search checks all 72,164 transitions. Only one history on this grid attains the ceiling. An independent scan of pure absorption exhausting the mass at 513 uniformly spaced radii from 2 to 6 also selects 4. The sampled gap for multiple pulses does not imply a gap for unrestricted timings.

The program uses 44 decimal digits with an absolute tolerance of $10^{-35}$ for identity and boundary checks. Algebraically empty reservoirs are set to zero after checking the residual. The largest mass discrepancy was below $4.4\times10^{-40}$ and the largest positive excess in $J-\mu_0$ below $9.1\times10^{-41}$. Repeating at 70 digits reproduced all tabulated values. These are numerical consistency tests.

## A control that breaks the radial condition

At $a=4$ keep $H$ unchanged while adding $z=\sqrt{c^2+\mu_0/a^4}-c$ to $R$. This exhausts the mass and satisfies the endpoint constraint. It gives $R_f\simeq0.002726755040600$, about **1.422 times the ceiling**. The imposed $p=0<|z|$ is impossible for nonnegative radial fluences. This control shows why a calculation using only the mass and energy changes can overstate the deliverable radiation.
