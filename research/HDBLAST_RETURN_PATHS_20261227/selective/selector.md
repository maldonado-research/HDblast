# A passive sorter would exceed the shell pressure limit

The [frozen examples](README.md) grant free sorting into narrow frequency bands. Charging the stored energy of a separate passive sorter changes the answer. In the model below, the selector alone would need more than $0.001439 J$ on the specified grid. The pressure ceiling for **all** stored radiation is below $0.0002435J$ at source age 0.10001. Even allowing overlapping frequency assignments subject to the example's detuning tolerance leaves the selector over budget.

## What the selector must do

Use the same stationary thermal inputs, unsmoothed angular pattern, normalized source times and stress $B/3$ as in the frozen example. Place the selector upstream of the resonators. It is a linear time-invariant network with nonnegative quadratic stored energy. All internal energy, including any delays used for selection, counts on the shell. Allow any number of dump channels and include their power in the balance. The downstream network may recycle power internally but sends no field back into the selector. There is no additional drive. Any filters preparing the admitted spectrum from thermal ports belong inside the selector.

Fix one scalar species and **one copy of degree** $n-1$. The hot input is a scalar temporal port with power norm $|x|^2$. Different frequencies of this port are not different input wires. For a unit incident amplitude at angular frequency $\omega$, let $S(\omega)$ be the output vector over all physical ports and $b(\omega)$ the internal state in energy coordinates. Both exclude the common factor $e^{-i\omega s}$. Use fixed reference planes. Write $E(\omega)=\|b(\omega)\|^2$. Require finite steady response and the balance
$$
\frac{d}{ds}\|b(s)\|^2=|x(s)|^2-\|y(s)\|^2
$$
also for a superposition of two simultaneous tones. Here $b(s),y(s)$ denote the full time-dependent state and output. The model uses complex power amplitudes, as in the row equations. It assumes a common temporal port normalization for the two tones.

Let $p(\omega)$ be the norm squared of the output projection onto **all** ports feeding resonators. The remaining ports return power locally. At frequency $\omega$ route only to rows in its assigned bin. Ports to distinct centers are physically orthogonal. On the grid, frequencies separated by $d=312.5$ necessarily feed disjoint rows, up to endpoint conventions of zero measure. More generally, if each row has a fixed center $\Omega$ and every populated row obeys $|2T(\omega-\Omega)|\le0.1$, then $|\omega-\Omega|\le312.5$ even for the fast branch. At $d=640$, no single row can be used at both frequencies. The second test permits multiple rows or overlapping assignments within the tolerance.

## Comparing two frequencies costs storage

Set $\omega_+=\omega+d$. A single tone gives $\|S(\omega)\|=1$. Equating the coefficients of $e^{-ids}$ in the energy balance for the sum of unit tones gives
$$
-id\,b(\omega)^\dagger b(\omega_+)=1-S(\omega)^\dagger S(\omega_+).
$$
Orthogonality here compares vectors of **port amplitudes** after stripping the time factors. It does not follow merely from distinct frequencies. Disjoint routed labels make the routed cross term vanish. The dump vectors can overlap arbitrarily. By Cauchy–Schwarz and the arithmetic-geometric mean inequality,
$$
\frac d2(E+E_+)\ge d\sqrt{EE_+}
\ge |1-S^\dagger S_+|
\ge 1-\sqrt{(1-p)(1-p_+)}
\ge \frac{p+p_+}{2}.
$$
No smooth-frequency approximation is used.

## Which frequency pairs are available?

Keep $n$ fixed. As frequency changes, the angle changes by
$$
q(\omega)=\left(\frac{\sqrt{n^2-1}}{1.8\omega}\right)^3,\qquad
q(\omega\pm d)=q(\omega)\left(\frac{\omega}{\omega\pm d}\right)^3 .
$$
Let $I_n$ be the intersection of the whole retained band $[136000,22560000]$ with the available angular cone $\ell\le q\le Q$, where $\ell=10^{-8}$ and $Q=\ell+1.25 f$ with $f=1.01J/C>0.00005$. Include both carrier parities on this hot input. Their subsequent routing is part of the selector. No power from outside $I_n$ is needed for the lower bound.

Every ray with $0.05\le v\le0.95$ lies at least $0.05 f>0.039Q$ from both angular edges by the formula for $G$. For either shift through 640 the change of $q$ is below $0.015Q$. At least one sign keeps $\omega\pm d$ in the retained frequency band, since its width exceeds $2d$. Thus every contributing central frequency participates in at least one pair inside $I_n$, including near the two frequency cutoffs. No assumption about the width of a grazing degree interval is needed.

## Thermal integral

At fixed degree the incident thermal weight per $d\omega$ is proportional to
$$
g(\omega)=\frac{\omega}{\exp(\omega/\Theta)-1}.
$$
The omitted positive factors, including multiplicities when summing copies, are common to power and energy. No angular Jacobian multiplies this fixed-degree frequency integral. We use the [harmonic thermal port model](../../HDBLAST_THERMAL_BANDS_20261226/modes.md) at $\Theta\ge1350000$. It gives $g(\omega_+)\le g(\omega)\le e^{d/\Theta}g(\omega_+)$, the second inequality because $x/(1-e^{-x})$ increases.

Multiply $d(E+E_+)\ge p+p_+$ by $g(\omega)$ and integrate where both frequencies lie in $I_n$. The two energy terms together cost at most $(1+e^{d/\Theta})\int_{I_n}gE\,d\omega$ before multiplying by $d$. The two power terms count at least $\int_{I_n,\,0.05\le v\le0.95}gp\,d\omega$ by the pair coverage above. Summing over thermal ports adds mean energies because the hot inputs are stationary and independent. The downstream system is passive and preserves degree and frequency, so it cannot emit more central power than it receives. The prescribed central output is $0.90 J$ since $Y\,dq=J\,dv$. Consequently
$$
\frac{B_{\rm selector}}J\ge \frac{0.90}{d(1+e^{d/1350000})}.
$$
The [rational check](selector.py) uses $e^x\le1/(1-x)$ for $0\le x<1$. It gives lower bounds of $0.001439$ for the grid and $0.000702$ even with the wider pairing. Run **python3 -IB selector.py**.

## Imperfect frequency separation

Let $P$ be the fixed orthogonal projection onto **all** routed ports, including any leakage into other rows. Keep all of the assumptions on thermal inputs, stored energy, the angular target, the retained frequency band and downstream passivity. Drop the bin and detuning requirements. Instead assume that for each incident copy and almost every pair in $I_n$ at the stated separation,
$$
|\langle PS(\omega),PS(\omega+d)\rangle|\le\rho\sqrt{p(\omega)p(\omega+d)} .
$$
This bounds normalized amplitude overlap in the physical port basis. It imposes no restriction on the overlap of the dump vectors. The inequality holds automatically when either routed power vanishes. The cross term can now lower $|1-S^\dagger S_+|$ by at most $\rho\sqrt{p p_+}\le\rho(p+p_+)/2$ relative to the previous lower bound. Thus
$$
d(E+E_+)\ge(1-\rho)(p+p_+),\qquad
\frac{B_{\rm selector}}J\ge\frac{0.90(1-\rho)}{d(1+e^{d/1350000})}.
$$
With $d=312.5$, even $\rho\le0.83$ forces $B_{\rm selector}/J>0.00024463$. With $d=640$, $\rho\le0.65$ forces $B_{\rm selector}/J>0.0002457$. Either overlap bound alone suffices for exclusion. No claim is made for an arbitrary imperfect sorter with unknown overlap.

The contradiction concerns a separate upstream sorter with sufficiently distinct routed ports at the test separation. It need not apply to a coupled selector and resonator with feedback across their interface, a common physical port carrying both frequencies into the same broad response, nonstationary preparation, angular conversion, or a different stress law. No energy cost is assigned merely because two thermal frequencies are distinguishable.

## Why an exact step is more expensive still

Consider a proposed **stationary** implementation of the alternating classes themselves, including the split used in the [short-line calculation](../launch.md). Suppose a fixed degree has a class boundary $\omega_*$ in the interior of its accessible interval. For a concrete example take $n=229000$ and $\omega_*=4000000$ at the frozen launch. For $|\omega-\omega_*|\le1000$, $0.000032<q(\omega)<0.000033$. This is inside the cone. The parity changes at the boundary.

Assume $p\ge p_*>0$ on both sides, arbitrarily close to that boundary, almost everywhere throughout these two adjacent intervals. Assume normalized routed overlap at most $\rho<1$ between the two sides, in particular zero for a hard assignment to two physical branches. The preceding two-tone argument with frequencies $\omega_*-x$ and $\omega_*+x$ gives
$$
 E(\omega_*-x)+E(\omega_*+x)\ \ge\ (1-\rho)p_*/x .
$$
For this statement use the overlap bound on the paired frequencies for almost every $x$. The thermal weight has a strictly positive minimum on this compact interval. Integrating from $\varepsilon$ to 1000 costs at least that minimum times $(1-\rho)p_*\log(1000/\varepsilon)$ in the single-port normalization. The cost diverges as $\varepsilon$ decreases to zero. With nonzero transmission right up to a sharp boundary, even a single degree forbids finite stationary mean energy for this separate sorter.

There is no divergence established here for an actual finite pulse. The result explains why a static separator with sharp bands and free memory cannot justify the prescribed carrier labels. It leaves room for a transition interval, a taper to zero at boundaries, or an integrated network whose final output uses a common thermal port. Each option changes the calculation of available power and the phase response.
