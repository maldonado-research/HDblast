# How to identify the return before the shell turns

The following are model tests. They suppose the scalar, the geometry or the channel can be read directly. A cosmological application still needs an observable, a physical clock calibration and competing sources.

## 1. One reading of the scalar speed

In all [48 interval calculations](events.csv), at channel time $s=3.25$ the shell is still contracting. Read the **proper** scalar speed $u$ at that **conformal** time. Both signals, both resolutions, the parameter boxes and the allowed wave and oscillator errors fit into the following ranges.

| Channel | Lower bound | Upper bound | Decision for measured speed |
|---|---:|---:|---|
| Fixed end, $D=2$ | −0.01123 | −0.00823 | Below 0 |
| Long channel, $D=10$ | 0.00782 | 0.01248 | Between 0 and 0.019 |
| Free end, $D=2$ | 0.02539 | 0.03584 | Above 0.019 |

The thresholds still work with any additive speed error up to 0.006 in magnitude. This is a classification among the three stipulated candidates at the specified time. No robustness to clock error, gain error, unknown incoming signal or change in the force law is implied. The thresholds were chosen after seeing the ranges. The long channel can have either far end.

## 2. Which way does energy flow?

Use $E=\alpha^4 r$. This removes the ordinary radiation scaling during contraction. Between $s=2$ and $2.25$, $E$ **rises by more than 0.000037** with the fixed end and **falls by more than 0.000027** with the free end. By $s=2.5$ the scalar is moving backwards for the fixed end. At the turn, more than 27% of the energy present at $s=2.25$ has flowed back to the scalar on net for every fixed-end case. At $m=.08,z=1$ this fraction exceeds 66%. The inference uses the exact identity $dE/dt=\alpha^4hu$ and the [enclosed samples](snapshots.csv).

A static spring alone with conformal energy $E=c\phi^2$ and constant $c$ cannot match these early data. The ratio $E/\phi^2$ exceeds 7 at $s=.25$ and is below .71 at $s=2$ across all cases. This excludes matching the measured pair of histories by that particular spring. It leaves other environments open.

## 3. Recover the first echo without differentiating a measured acceleration

For a window $[a,b]$ in channel time after the incident signal has stopped, define
$$
 Y[a,b]=-[\alpha^3u]_a^b-
 \int_{t(a)}^{t(b)}\alpha^3(b_s^2u+V_\phi)\,dt
 -z[\phi]_a^b .
$$
Here $b_s$ denotes the incident coupling. The subscript is part of its name. Integrating the scalar equation cancels the expansion term exactly. The first two terms give $\int_a^b\alpha^4(h+f)\,ds$. The last term removes the prompt part of the channel. On $[2,2.25]$ only the first return is possible for $D=2$, hence
$$
 |Y[2,2.25]+2zR\phi(.25)|\le .25(10^{-6}+4\times10^{-9})=2.51\times10^{-7}.
$$
For $D=10$ the same error bounds $|Y|$ itself. Here $\phi(.25)$ denotes the value at channel time .25 and $\phi(0)=0$. The bound includes the finite approximation and charged feedback, with $\alpha\le1$. For $D=2$ the magnitude of $Y$ exceeds .0088, with positive sign for the fixed end. This test needs the specified coupling and an integral over the field history. The stated error is from the model alone.

## 4. A separate two-pulse experiment that works even for a single oscillator

The coupled shell runs use a conservative sufficient cutoff. A simpler controlled experiment illustrates a feature that survives **every** positive mode count of the [primary shifted-oscillator system](cutoff.md). Prescribe the endpoint velocity. Take a nonzero first pulse $p$ supported on $[0,d]$ with $d<D$, followed by $\sigma p(s-D)$ with $\sigma=\pm1$. The second pulse multiplies each complex velocity integral in the energy by
$$
 1+\sigma e^{-ik_nD}=1-\sigma R.
$$
The static strain term is present only for $R=-1$ and its displacement acquires the same factor. Thus, whenever the energy $E_1$ after the first pulse is positive,
$$
 \boxed{\displaystyle \frac{E_2}{E_1}=(1-\sigma R)^2 .}
$$
In particular a same-sign copy leaves **zero** stored energy at a free end and **four times** the initial stored energy at a fixed end. The extra energy in the latter case comes from the work of the second drive. An opposite-sign copy swaps the outcomes. This is a consequence of the exactly spaced spectrum and lossless coupling. The infinite line obeys the same rule by the [outgoing-wave formula](channel.md). A generic perturbed spectrum need not.

There is a quantitative tolerance to an imperfect second pulse. Let the additive error $e$ be supported within that second window. The norm of its contribution to the oscillator amplitude vector, including the static coordinate, is at most $\sqrt z\|e\|_2$. Indeed the energy of its finite response cannot exceed that of the full line on this isolated pulse, $z\int e^2 ds$. By the triangle inequality
$$
 \left|\sqrt{E_2/E_1}-|1-\sigma R|\right|
 \le \sqrt{z/E_1}\,\|e\|_2 .
$$
For $D=2$ and $p(s)=\sin(\pi s)$ on $[0,1]$, the first oscillatory mode alone contributes $z/4$ for a fixed end and $32z/(9\pi^2)$ for a free end. Therefore $\|e\|_2<1/2$ suffices to separate the outcomes at $E_2/E_1=1$, for any $N\ge1$. This tolerance assumes exact energy readings, identical spectrum and known timing.

The [mode sums](modes.py) check the normalization, signs and convergence for this pulse. The [rational checks](signature.py) verify the margins in Sections 1–3. The pulse experiment prescribes a boundary motion that the shell need not execute. The equality of the line and oscillator responses also explains why an echo alone cannot establish the dimensionality of its source.

### Sharp uniform tolerance for the half-sine

For this pulse the largest open error ball that keeps the threshold test valid for every primary $N\ge1$ and both ends has radius
$$
 \rho=\sqrt{\frac{32/(9\pi^2)}{1/2+1/\pi}}=0.663506\ldots .
$$
For a fixed end the first oscillator plus static term give $E_1/z\ge1/4+2/\pi^2>\rho^2$. For a free end with at least two oscillators the first two terms give $E_1/z\ge(32/9+32/25)/\pi^2>\rho^2$. Thus the preceding norm bound suffices in both cases.

For a single free-end oscillator the normalized error map on real velocities has components given by the inner products against $\cos(\pi q/2)$ and $\sin(\pi q/2)$ on $[0,1]$, up to a common sign from translation. The Gram matrix has diagonal $1/2$ and off-diagonal $1/\pi$. Its largest eigenvalue is $1/2+1/\pi$. The half-sine maps to $(4/(3\pi),4/(3\pi))$, parallel to the corresponding eigenvector. Thus the threshold is safe for $\|e\|_2<\rho$ even here. In the cancelling experiment an error proportional to the sum of the two basis functions with norm exactly $\rho$ gives $E_2/E_1=1$. Sharpness refers to real square-integrable pulse errors and this threshold, with the rest of the experiment fixed.
