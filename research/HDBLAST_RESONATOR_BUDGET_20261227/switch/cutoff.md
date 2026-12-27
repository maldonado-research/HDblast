# Trading slow carriers for a faster switch

[Study](../README.md) · [Why the original bank fails](switch.md) · [Exact arithmetic](cutoff.py)

A small population of slow oscillators limits the speed of a common gate. Remove those oscillators. Does enough power remain, and how much of the stress budget is left? **In a programmed oscillator model the trade works.** The model grants batch preparation and counts the full energy held by each pair, including the portion returned unused.

## A different choice of carriers

Use the [fixed thermal classes](../split/split.md) and the same corrected, causally averaged feed with width $10^{-5}$ and shorter storage lifetime $.00016$. Keep the alternating labels and replace the lower angular frequency 136000 by **680000**, in inverse model time. The upper end stays at 22560000. Since $.68<\Theta/10^6<1.41$, the retained band contains all of $1\le x=\omega/\Theta\le16$.

Repeat the class bounds with whole cells inside $[1,16]$. The additional tail costs at most $\int_0^1 x^3 dx=1/4$ in each of the energy and entropy coefficient sums. Edge and grid estimates remain valid. Each class therefore supplies a fraction above $.4745-.25/24$ with entropy coefficient above $2.86-.25=2.61$. With demand below $.442$ as checked below, the power split obeys $t<.953$. The bound on $E_0^2+E_1^2$ becomes 322 and the moment factor exceeds .352. Thus the frozen thermal split has local entropy excess greater than
$$
 \frac{2.61(11.2)}{322(1.252)}\left(\frac12+\frac{.352}{6}+\frac{.352^2}{12}\right)>.041 .
$$
This uses the earlier demand lower bound from age .05. Reducing the material energy only increases demand expressed in thermal units. At earlier ages concavity still supplies the unity bound.

Use the equal-frequency [two-oscillator gate](switch.md) of duration $\Delta=2.1\,10^{-6}$ with a sine-squared ramp of length $.02\Delta$ at each end and a flat middle. Then $\theta=\arcsin\sqrt t<1.36$ and the peak coupling lies below $1.36/(.98\Delta)<680000$. Both instantaneous oscillator frequencies remain positive and the pulse has zero net drive work. Assign the split to the cohort's handoff age.

## Counting the whole bank

Use a fixed bank energy $C=.264\Delta=5.544\,10^{-7}$ with pressure $C/3$. A cohort handed over at $s$ is loaded at $s-\Delta$ with the specified thermal occupations for **handoff** at $s$. Grant access only to the populated angular support, of length below $1.252 f$. Its gross power $H$, including all carriers there in the new band, is below
$$
 1.252(1.01)\frac{25.2}{24.88}(.205)<.264 .
$$
This follows from the harmonic upper sum, $I_4>24.88$, $J_0<.205$, and material energy below the original unsmoothed $\Sigma$ because the reserve exceeds $.205\,10^{-5}$. The earlier pressure law becomes
$$
 V=V_*-B/3-C/3,\qquad U=\tilde\Sigma-V_*-2(B+C)/3 ,
$$
where $B$ is the original exponential inventory. With $U_{\min}=.75(.064)-1.4\,10^{-5}-2C/3-3.1\,10^{-10}$ the temperature stays inside the claimed band. The [prior demand estimate](../../HDBLAST_POSITIVE_TRACKING_20261227/smooth/smooth.md) now gives
$$
 .441\left(1+\frac{1.4\,10^{-5}+2C/3+3.1\,10^{-10}}{U_{\min}}\right)^3<.442 .
$$
The tiny extra allowance covers the change of $U$ under the optional line perturbation below.

Fill the rest of each batch with idle radiation at rate $.264-H$ and return that radiation locally. Set $H=0$ outside the experiment. At each age the gross intake for the next cohort is .264 and the gross return from the completed one is $.264-P$ with $P$ the power admitted into storage. The bank stays full and the net draw is $P$. This explicitly uses preloading before age zero and a predetermined schedule. The downstream exponential stores start empty.

## Margin for every age

The [earlier pressure bound](../../HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.md) can be tightened for this comparison. Before adding the bank or smoothing, $V-R>2\,10^{-7}$ throughout.

* From age 0 through .15, $.18<\Sigma<.203$ implies $J_0>.18$. When the launch fraction $w\ge.99$, the prior shorter-lifetime threshold gives a margin above $.99(.18)(.000162313989-.00016)/2$. Otherwise the direct term $KJ_0(1-w)$ alone covers the reserve, radiation and this margin.
* From .15 through .52 use monotonicity of $Kd-R/J_0$ and evaluate it at effective age .10 with the prior integer quadrature. Once steering begins the earlier margin exceeds $3\,10^{-6}$.

The causal average changes the ratio of the junction prefactors by at most $\epsilon=.56\,10^{-5}$ and adds a nonnegative variance term. Subtracting the whole bank leaves
$$
 V-R>(1-\epsilon)(R+2\,10^{-7})-\epsilon\tau(.205)/2-R-C/3
 >1.50\,10^{-8}.
$$
The constant bank does not change the pressure derivative. If the [fixed lines](../paths/paths.md) replace exponential release with the same supplied feed, $|\delta V_*|<3\,10^{-10}$ and $|\delta B|<1.57\,10^{-14}$. Even after these changes the reserve surplus exceeds $1.47\,10^{-8}$. This last statement concerns stress and capacity. The emitted history changes slightly.

## What is still missing

This test assumes the batches exist, have the specified occupations and remain independent until switching. Finite preparation time, the resolution of orthogonal carriers, the phase of released fields, the mass and stress of hardware, and the work of scheduling, resetting and thermalizing the unused returns remain open. In particular the frozen entropy inequality does not prove an entropy balance between preparation and handoff at different temperatures. A load assembled causally from one propagating thermal field may have too few independent modes. Zero work of a pair does not make the full cycle free.
