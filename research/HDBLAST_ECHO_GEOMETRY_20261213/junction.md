# Partial reflections with the same returned power

A fixed end sends a displacement wave back with reversed sign. A free end sends it back with unchanged sign. Both are perfect reflectors. What happens if only a small part of the wave returns and most of its energy continues into a second channel?

Keep $z=1$, $D=2$ and $m=0.08$ fixed. Replace the endpoint at $x=D/2$ with a freely joined second line of impedance $z_2>0$. Keep the same conformal action density in both segments, changing only the positive coefficient. Take the second segment semi-infinite with no incoming disturbance. Equivalently take it long enough that no return from its far end can arrive by $s=9/.94$, for example length 10. All energy in the second segment still contributes to the shell with the same radiation scaling. This is an ideal wave system. There is no thermalization assumption.

## Results from the four archived files

With equal magnitudes of reflection coefficient, the sign changes the outcome. The complete closed intervals in this table were run directly. Times are proper model units after contact.

| Signed amplitude R | Fraction of incident power reflected | First turn or exclusion checkpoint |
|---|---|---|
| −0.300 to −0.299 | 8.9401% to 9% | Turn at 6.16–7.39 |
| +0.299 to +0.300 | 8.9401% to 9% | Exclusion by 6.22 |
| −0.316 to −0.310 | 9.61% to 9.9856% | Turn at 5.94–6.74 |
| +0.310 to +0.316 | 9.61% to 9.9856% | Exclusion by 6.19 |

The 16 cases use two incident signals, two input grids and four reflection intervals. Both levels of integrator refinement agreed on every classification. The turning histories retain 97.09–97.22% of their initial radius. Their scalar speed is positive at the turn. The perfect fixed end reverses the field in the public calculation. The partial-return examples show that a reversal of the scalar itself is not a necessary condition for the shell to turn in the broader family.

## Junction and energy

Continuity of displacement at the interface gives transmitted amplitude $1+R$ for a wave of unit incoming amplitude. Variation of the matched endpoint gives continuity of $zX_x$, hence
$$
 z(1-R)=z_2(1+R),\quad
 R=\frac{z-z_2}{z+z_2},\quad
 \frac{z_2}{z}=\frac{1-R}{1+R}.
$$
The reflected and transmitted power fractions for a traveling wave incident on that interface are $R^2$ and $1-R^2$. These are fractions of the incident power **at the internal interface**. They are neither fractions of the original external signal nor fractions of the total energy of the shell.

Reciprocal choices of $z_2/z$ give equal reflected fractions but opposite signs of $R$. For example $13/7$ and $7/13$ give $-0.3$ and $+0.3$. Both transmit 91% and reflect 9% at each encounter. Later encounters need not have equal absolute incident energy because the paths diverge.

Use the definitions of the [channel calculation](https://github.com/maldonado-research/HDblast/blob/54e820f469b50718b8c928b6d4d41de5416874ff/research/HDBLAST_FINITE_CHANNEL_20261213/channel.md). In channel time $s$, set $v=\alpha u$ and let $A$ be the outgoing velocity, extended by zero before contact. Then
$$
 A(s)=v(s)-R A(s-D),\quad
 P=z[v(s)-2R A(s-D)],\quad h=P/\alpha^4 .
$$
The force uses the same finite delay sum as the public solver with $(-R)^k$ for the $k$th return. The **total** conformal energy in both segments is
$$
 E(s)=z\int_{s-D}^s A(q)^2dq+
 z(1-R^2)\int_{0}^{(s-D)_+} A(q)^2dq .
$$
For example, energy in the outgoing part of the first segment samples the last $D/2$ of the history. Its returning part samples the preceding $D/2$ with weight $R^2$. The transmitted energy has weight $1-R^2$ through $s-D/2$. Adding gives the stated expression. Direct differentiation yields $E_s=z(A^2-R^2A(s-D)^2)=Pv$. Thus the work is conserved and $r=E/\alpha^4\ge0$. Both segments have pressure $r_i/3$ by the same metric variation.

For two nonoverlapping prescribed endpoint pulses one round trip apart, with second amplitude $a$ times the first, the ratio immediately after pulse 2 is
$$
 E_2/E_1=1-R^2+(a-R)^2=1+a^2-2aR .
$$
The same-sign copy gives 2.6 and 1.4 for $R=-.3$ and $+.3$. This is a possible test on a driven system, separate from the dynamical shell histories.

## What transfers from the published proof

The extra positive term in $E$ preserves $z\int_{s-D}^s A^2\le E$. With $|R|\le1$ this leaves the integral estimate for the reflected part of $h$ in [the wave bound](../HDBLAST_FINITE_CHANNEL_20261213/waves.md) unchanged or stronger. The pointwise bound follows by summing at most six delayed copies with coefficients of magnitude at most one. All positive-density, zero-trace, total-work and local regularity assumptions used by the solver remain valid. Use the exact joined lines here. The finite oscillator approximation in [the truncation proof](../HDBLAST_FINITE_CHANNEL_20261213/cutoff.md) was derived for perfect ends and is **not** used in this supplement.

The code reads the archived C++ source, replaces the single integer reflection sign by a closed interval of rational reflection amplitudes and encloses all powers by interval multiplication. The finite-mode force discrepancy is zero. It does not assume that an interval of outcomes follows from two endpoint runs. The contact inputs and local charge states are those in the public study. Each proposed turn still needs a strictly positive derivative. Each blocked result uses the same pressure obstruction. An exclusion assumes the same regular gravity, potential between zero and its maximum from the checkpoint onward and a proposed first turn at radius fraction at least $10^{-4}$.

## Reproduce

Run `python -I -B partial.py` from this directory with Python 3.12 and g++ supporting C++17 on an IEEE binary64 system. The driver verifies the digest of the adjacent solver, applies explicit source substitutions in a temporary directory and compares the replay to [partial.csv](partial.csv) and [windows.csv](windows.csv). See the [interval proof](../HDBLAST_FINITE_CHANNEL_20261213/enclosures.md). It checks three additional controls with $R=-1,0,+1$ and uses two levels of refinement throughout. The second level halves all step lengths, including each incident segment. Empty event entries carry no assertion. All event bounds use outward rounding to six decimal places.

The reflection ranges were chosen after exploring outcomes. They do not define a critical value. For example, at some weaker negative reflections the exploratory integrator ran out of its nine-unit window or could not separate the first turn from zero with the available precision. Those inconclusive cases supply no evidence either way. This is a hypothesis about a passive junction. It cannot establish an astronomical observation or a higher-dimensional origin.
