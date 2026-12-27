# A common comparison that resolves the improvement

[Overview](README.md) · [Arithmetic](baseline.py) · [Original injection](../HDBLAST_RADIATION_STORAGE_20261226/budget/budget.md) · [Corrected upper bounds](upper/upper.md)

A single fixed angular cut separates the original feed from the corrected one. This comparison uses emitter ages $[a,b]=[0.52,0.80]$, the wider A and B commands of amplitude 0.004 and a total emitted power $J$ that decreases across this interval. The statistic is the power-weighted mean total variation distance at emission, with unit value for disjoint angular supports.

For the original feed, each branch receives the target shape at the **entry** time. Work with a branch of lifetime $T$ normalized to full power. Let $m(s)$ be the target fraction below $q=0.00030$, and $Z$ be actual minus target emitted power on this set. Then
$$
 TZ'+Z=-TJm',\qquad
 \int_{a}^c Z\,ds=T\left[J(a)+\int_a^c J'm\,ds - Z(c)\right]\ge T[J(c)-Z(c)] .
$$
Indeed, the branch input on that set is $(J+TJ')m$. All earlier directions at $a$ are inside the cut, so $m(a)=1$ and $Z(a)=0$. At the chosen end $c$, $m(c)=0$. The last inequality uses $0\le m\le1$ and $J'\le0$. It allows intermediate reversals.

* In A the copy of weight 3/4 reaches its plateau at age 0.72. In B it does so at 0.66. Set $c=0.736$ and $0.676$, respectively. Each plateau lasts 0.035. From two steering relaxation times into that plateau the coordinate is at least $0.003(1-e^{-2})$, sufficient to put the entire band above the cut. Thus $Z(c)$ is a decaying remnant, below $0.205\exp(-0.005/0.00032)<3\times10^{-7}$ for both branches tested.
* Since $J(c)\ge J(0.736)>0.1445$ and $\int_a^b J\,ds=\Sigma(a)-\Sigma(b)$, averaging the two signed cap excesses and dividing by the total gives **over 486 ppm at $\tau=0.00010$ and over 778 ppm at $\tau=0.00016$**. The actual distance uses the supremum over sets at each time and is therefore at least this large. The bounds are deliberately conservative.
* The same cut works for the [causally smoothed comparison](smooth/smooth.md). Translate all three ages back by any delay up to $10^{-5}$. The start still precedes steering and the final cap has been empty for more than 0.005. Integrating the inequality over delays bounds the signed cap excess against the equally smoothed target. The smoothed denominator increases by at most $0.205$ times the maximum delay. The arithmetic already includes that cost.

This is a lower bound for the **original** feed only. The separate [universal lower bounds](lower/lower.md) allow arbitrary angular inputs and still require some error. The smaller upper bounds for the new feed come from a constructive input, without assuming that this input minimizes the time-integrated distance.
