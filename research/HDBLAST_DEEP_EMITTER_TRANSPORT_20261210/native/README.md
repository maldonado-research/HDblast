# Transport using the two archived oscillator preparations

The isolated source calculation calibrated two fast oscillators to the earlier pulse. We preserve their frequencies, couplings and initial distribution of energy between the two displacements, with both modes released from rest. In each tube the signed energy coordinates obey $\dot q=\Omega v$, $\dot v=-\Omega q-gg^Tv/2$, for diagonal $\Omega$ and coupling vector $g$. For $y=(q,v)$ the normalization is $\lVert y(0)\rVert=1$ and $d\lVert y\rVert^2/ds=-(g^Tv)^2$. We use the resulting nonnegative power envelope on the source clock to drive the finite gravitating source. The prescribed source energy and luminosity are

$$
E=E_0(1-f+f\lVert y\rVert^2),\qquad P=fE_0(g^Tv)^2 .
$$

The effective source is a radiating dust shell with this loss law. A microscopic oscillator shell would also have material stresses. This calculation preserves the archived proper-time shape and checks its energy integral. It does not propagate the signed electromagnetic field or feed reflected waves back into the oscillators. [Archived source calibration](https://github.com/maldonado-research/HDblast/tree/ad177619af5976344c89bd45a9fa73ef1d1a8e72/research/HDBLAST_POLARIZATION_EMITTER_20261203/moments) · [Archived source directions](https://github.com/maldonado-research/HDblast/tree/ad177619af5976344c89bd45a9fa73ef1d1a8e72/research/HDBLAST_EMITTER_INTERFERENCE_20261203/runs)

## How much reaches the wall?

The native current-sheet model emitted half its lost energy toward the receiving wall and half away from it. Here $f=0.5$ gives the same power toward the receiver. The other half remains in each tube as rest energy to preserve the specified vacuum interior. Fractions 0.01 and 0.9 are sensitivity tests. The latter sends a greater share toward the receiver than the archived current sheet could direct there. Two source copies radiate, one on each side. Each illuminated part of the receiver perfectly absorbs the local incident energy into a radiation fluid. Energy spent on source recoil and the changing photon frequency affect the observed result.

| Center source fraction | Total emitted toward the wall | Absorbed by the wall | Received / emitted | Analytic cap on absorption |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | 0.0195623 | 0.00646354 | 33.04% | 0.00648805 |
| 0.50 | 0.978115 | 0.243565 | 24.90% | 0.244524 |
| 0.90 | 1.760607 | 0.321516 | 18.26% | 0.322772 |

All energies are per unit comoving solid angle. These rows end after two periods of the lower-frequency donor ($s=0.00831272$), by which time each profile has emitted more than 99.99999998% of its assigned budget. At the 50% split, the offset initial preparation delivers 0.243558. For the center preparation the middle 80% of emitted energy spans 0.000941 on the source clock. The middle 80% of received energy spans 0.003650 on the wall clock. The redshift changes throughout emission. The linear local radiation contribution at the end is 20.38% of the two radiation-like terms in the gravitational constraint. [Profile-independent ceiling](../proof.md) · [Numerical records](results.json)

Extending the two 90% sources to four donor periods reaches the positive cutoff of the outgoing time coordinate before the requested endpoint. The additional recorded deposition after two periods is below $10^{-11}$ for each preparation. We report where that exterior calculation stops. The existence and fate of later rays require a regular continuation.

## Can the original trigger time be recovered?

Before any radiation reaches the receiver it follows the vacuum solution $a^2=4-\tau^2$. For a radial light ray sent on the common initial static slice the clock at the front satisfies

$$
\int_{R_0}^{2}\frac{dr}{1+r^2-4/r^2}
=\int_0^{\tau_1}\frac{\sqrt{4-t^2}\,dt}{4-t^2-t}.
$$

At the largest allowed starting radius for the registered massive source, $\tau_1=0.91157641$. A smaller radius on the same slice delays this ray. Early activation in the archived four- and eightfold runs occurred during $\tau=0.00216307$–$0.00235264$. The required incident energy from this source is unavailable then. Inverting the light-ray equation for each recorded deadline gives the minimum radius that can communicate in time. At the eightfold center even-coupling event ($\tau=0.00218970$) it is 1.99563136, where the maximum allowed gravitating energy is 0.473183. The original calibrated energy was 0.978115. These tests assume simultaneous initial data and an initially empty gap. [Earlier trigger records](https://github.com/maldonado-research/HDblast/tree/ad177619af5976344c89bd45a9fa73ef1d1a8e72/research/HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/early) · [Mass bound](../../HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/emitter.md)
