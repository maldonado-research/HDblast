# Can one nonlinear gauge field make the first hot gas?

**It falls short in this restricted calculation.** For a single spatially uniform SU(2) configuration inside SU(3), even assigning all of its energy and all the energy it has released to a hot bath gives less than one part in 5.77 billion of the minimum required for small bias at the specified handoff. The estimate uses bounds on the driving motion and on the speed at handoff. It applies to any driving history satisfying those bounds, including ones with feedback. The simulated histories check the assumptions only on interpolated cold solutions.

This follow-up was developed after the [planned grid](plan.md). It examines a different degree of freedom from the high spatial harmonics in the [linear vacuum test](vacuum.md). The two results are compatible. The high harmonics have no nonlinear saturation in that test. Here a specific self-interaction limits the work a uniform configuration can absorb. This bound does not extend to a full gauge field with spatial structure.

## One driver, one gauge configuration and a possible drain

Use the standard index-one SU(2) subgroup of SU(3), canonical kinetic terms, $g_{\rm YM}^2=4\pi\alpha$ and the coupling $\alpha\Phi F^a_{\mu\nu}\widetilde F^{a\mu\nu}/(8\pi f)$ of the vacuum test. Let $e^a$ be a left-invariant orthonormal coframe on the unit three-sphere with $de^a=-\epsilon^a{}_{bc}e^b\wedge e^c$. Set the gauge potential to $(1+q)e^a/g_{\rm YM}$ in temporal gauge. In conformal time $d\eta=dt/a$, the conformal electric and magnetic components are $q'\delta_i^a/g_{\rm YM}$ and $(q^2-1)\delta_i^a/g_{\rm YM}$. See [Ivanova, Lechtenfeld and Popov, §§2–4](https://arxiv.org/abs/1704.07456) for this sphere reduction without the rolling field. Primes here mean $d/d\eta$.

Define $A=au$, $B=\sqrt6 M_4\alpha/(2\pi f)$ and $W(q)=q^3/3-q$. With no drain the conformal Lagrangian per unit three-sphere volume is

$$
\frac{3}{2g_{\rm YM}^2}\left[q'^2-(q^2-1)^2
\ \pm\ \frac{\alpha\Phi}{\pi f}\frac{dW}{d\eta}\right].
$$

The two signs correspond to orientation choices. Allow a passive drain with force $-\nu q'$, $\nu\ge0$. Write $X=[q'^2+(q^2-1)^2]/2$ and let $Y\ge0$ track the drained energy in the same conformal units, with the products redshifting like radiation. The equations give

$$
q''+2q(q^2-1)+\nu q'=\pm BA(q^2-1),\qquad
Y'=\nu q'^2,\qquad Z'=\pm BA\,W',\quad Z=X+Y.
$$

Thus $\rho_{\rm total}=3Z/[g_{\rm YM}^2(La)^4]$. The proof only uses the last energy identity and $Y\ge0$. It allows arbitrary internal transfers satisfying these conditions. No other independent source drives the drain. For exact classical vacuum $q=\pm1$, $q'=0$ the mode stays at rest. We allow a small initial disturbance $Z_i\le1$ as an explicit hypothesis. This is a classical energy allowance, with no quantum vacuum prescription.

## A bound on work, independent of the drain rate

Suppose $B\ge100$, $A_i=0$ and $\mathcal V=|A_f|+\mathrm{TV}_{[i,f]}(A)\le1.48$, where TV denotes total variation. The same bound holds on every prefix by the triangle inequality. Integration by parts therefore gives

$$
Z(s)\le1+B\mathcal V\max_{i\le t\le s}|W(q(t))|.
$$

Suppose $Z$ first reaches $B^4/2$. Up to that time $(q^2-1)^2\le2Z\le B^4$, so $|q|\le\sqrt{1+B^2}<cB$ for $c=1.0001$. At the proposed first crossing,

$$
\frac{Z}{B^4}\le 10^{-8}+1.48\left(\frac{c^3}{3}+10^{-4}c\right)<0.494 .
$$

This contradicts $Z/B^4=1/2$. Rapid draining cannot evade this energy bound. If the scalar feels the energy transfer, one must check $\mathcal V$ again on the resulting history.

## Compare with the thermal requirement

Give the configuration every advantage by converting all of $X+Y$ into an ideal gas at handoff. Write $D=\pi^2 g_*/30$ for the receiving bath. For thermal bias $|d\Phi/d\tau|/(fT)\le\epsilon_{\max}$ we require $T\ge\sqrt6 M_4|u|/(Lf\epsilon_{\max})$. Using the actual handoff speed, the ratio satisfies

$$
\frac{\rho_{\rm required}}{\rho_{\rm total}}>
\frac{2g_{\rm YM}^2 D}{3}
\left(\frac{2\pi a|u|}{\alpha\epsilon_{\max}}\right)^4 .
$$

For nonzero speed and zero available energy the requirement already fails. At $a|u|\ge0.18$, $\alpha=0.05$, $\epsilon_{\max}=0.1$ and $g_*=16$, the right side exceeds $5.77\times10^9$. A pure SU(2) bath with six degrees of freedom still gives a factor above $2.16\times10^9$. The scales $L,f,M_4$ cancel in the ratio, subject to $B\ge100$ and the stated assumptions. For example, $K=1000$ in the SU(3) benchmark gives $B\simeq5.20\times10^9$.

Equivalently, at the same variation bound and SU(3) inputs, supplying the entire bath via this one channel requires **$a|u|<0.000654$**. Such a speed reduction would demand a new calculation of the climb. Other directly driven harmonics, a pre-existing bath, a far larger variation of the drive, a time-dependent coupling or a different transition to thermal physics are outside this test.

## Numerical assumptions

For piecewise-linear $a,u$ use $\mathrm{TV}(au)\le\max|a|\,\mathrm{TV}(u)+\max|u|\,\mathrm{TV}(a)$. Variation is independent of monotone time reparametrization. At the cold cut let the kinetic debit be at most 1%. A downward jump in positive $A$ at this instant adds just as much variation as it removes from $|A_f|$.

| Source | Upper estimate for $\mathcal V$, rounded up | Minimum $au$ after up to 1% debit, rounded down |
|---|---:|---:|
| 0 | 1.47410 | 0.18703 |
| 1 | 1.46534 | 0.18168 |

The table encloses the sampled calculations at 2,048, 4,096, 8,192 and 16,384 steps. It is not an enclosure of the continuum solution or of a self-consistent plasma trajectory. Run `python -I -B uniform.py 2048 4096 8192 16384` to recompute these numbers. [uniform.py](uniform.py) checks the crossing inequality and conservative ratio using fractions. Every new replay in [grid.py](grid.py) tests the variation and speed assumptions.
