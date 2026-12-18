# Locating the edge of the channel with a mobile spectator

The [elementary trial](opening.md) can be sharpened. In the single residual slab $K_J$, the energy of the available outgoing state reaches a specified $E$ when the bottom of $K_J+b$ reaches zero, with $b=6-E$. This is a threshold for one channel only. The [separate two-slab inequality](sharp.md) shows why this channel also decides closure in the cases tabulated here.

| Tested total energy | Lower hopping | Upper hopping |
|---:|---:|---:|
| 4.98 | 0.0387784784446 | 0.0387784784447 |
| 4.999 | 0.0584425817208 | 0.0584425817209 |
| 5.000 | 0.0594981878656 | 0.0594981878657 |
| 5.001 | 0.0605559026689 | 0.0605559026690 |
| 5.02 | 0.0810616960797 | 0.0810616960798 |

**Meaning.** At the left value, $K_J+b$ has a strictly negative direction. At the right it is strictly positive. The bottom varies continuously and monotonically because the kinetic perturbation is nonnegative and bounded. At zero the level lies strictly below the essential spectrum and must have a nonzero pair component, since the donor block alone is strictly positive. The Dirichlet Laplacian has zero kernel on square-summable sequences, so testing the eigenstate at smaller hopping gives strict negativity. This also gives uniqueness of a zero.

## Checking the enclosure

In [residual.py](residual.py) keep the donor and sites 1 through 9. Restrict the rest to zero for the upper form. For the lower form cancel the last bond by paying $J$ on both sides, from $-2J{\rm Re}\,\bar u v\ge-J(|u|^2+|v|^2)$. The omitted relative kinetic energy after this penalty is still a sum of squares of differences. Its constant shift $b-\delta$ is strictly positive. The retained side receives the diagonal correction $-J$. All spatially free exterior matrices stay positive after this correction.

Use the [directed interval and elimination method](https://github.com/maldonado-research/HDblast/blob/66dabfb76d10bc47eec93773aa8f7c30f12d77cc/research/HDBLAST_INDEPENDENT_20261215/channels.md#comparing-the-infinite-problem-with-rational-forms) implemented by the unchanged arithmetic routines in [checks.py](checks.py). Scale by 20. Each exterior has one retained length 9.7 with a free end for the lower comparison and a zero end for the upper. Add its endpoint form to the corresponding face of the central slab. Count signs after symmetric pivot elimination. The script prints the bracketing integers in units of $10^{-13}$. The comparisons decide the signs using integers and rational inputs.

[ground.py](ground.py) reruns the endpoint sign comparisons. As a separate numerical check it diagonalizes the free and central internal matrices, with 10, 24 and 50 daughter sites. In the spatially even sector match the whole free exterior with the central half-slab. If $A$ is the free internal matrix and $B=A-X$, the matching matrix is

$$
\sqrt{20(A+b)}-Q\tan(QL/2),\qquad Q^2=-20(B+b).
$$

Following the lowest matching eigenvalue reproduces the table. These floating-point roots serve only as diagnostics. All channel energies are theoretical, in units of the environment hopping.
