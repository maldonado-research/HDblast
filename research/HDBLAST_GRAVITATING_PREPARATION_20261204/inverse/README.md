# Can an initially expanding shell be brought to rest at radius 2?

**One gravitating copy permits a positive-mass local solution of the inverse problem in this model.** Its initial radius and expansion rate are adjusted before the preparation. By eight high-mode periods after the radiation port starts opening, the shell reaches $a=2,H=0$. At that time it is at a local maximum in radius and the slow field still carries energy. These characteristics distinguish this endpoint from the original empty-shell launch.

## Inverse calculation

The forward study specifies initial geometries and predicts their evolution. Here we change the question and adjust two launch parameters to reach a chosen geometric endpoint. For each source angle and copy count $\kappa$, we set $e_0=\kappa U_0/a_0^3$ and calculate the required bulk mass,

$$
\mu_0=a_0^4\left[H_0^2+a_0^{-2}-e_0(2+e_0)\right].
$$

Shooting in $(a_0,H_0)$ allows trial states on either side of $H_0=0$ without a square-root singularity. The initial slow oscillator is empty and the two original donors start at rest at their fixed, registered energies. The smooth coupling ratio is 0.96. The closed system evolves through the sixth donor displacement zero. After decoupling it coasts to the first zero of the total emitting current. Its complete state starts the one-way radiation port of the forward model. The port opens over one donor period. The residuals to be set to zero are $a_{\rm end}-2$ and $H_{\rm end}$ at eight donor periods counted from the current zero. The original forward comparisons keep their own initial states.

| Local eight-period solution | $a_0$ | $H_0$ | $\mu_0$ | $\mu_{\rm end}$ | Final slow energy per copy |
|---|---:|---:|---:|---:|---:|
| One copy, center | 1.99573906 | 0.13255940 | 0.11741312 | 3.99736825 | 0.00065791 |
| One copy, positive offset | 1.99574014 | 0.13256028 | 0.11741984 | 3.99739382 | 0.00065152 |
| Two copies, center | 1.99198668 | 0.25506147 | −3.76566093 | 3.99473010 | 0.00065868 |
| Two copies, positive offset | 1.99198883 | 0.25506294 | −3.76564251 | 3.99478130 | 0.00065228 |

The two-copy trajectories in this table start with negative bulk mass and are diagnostic continuations outside the nonnegative-mass model. Even though their emitted flux brings the mass through zero later, their initial states do not qualify as positive-mass solutions. This is a local numerical search and does not exclude distant solutions or different emission models.

## Why the one-copy endpoint is a maximum

For the center case the expanding shell opens its port at $a=1.99901323$, $H=0.13034611$. In the forward evolution the accumulated outgoing flux subtracts $0.12223549$ from $H$, while the other gravitational and pressure terms contribute $-0.00811062$. The integrated contributions account for $H$ reaching zero. The terminal derivative is $\dot H=-0.24983970$, giving $\ddot a=a\dot H<0$. The high modes have released essentially all their energy. The remaining high energy per copy is approximately $1.76\times 10^{-41}$ in the center run. The pulse transfers a comoving energy of about 0.97743 into the outgoing stream. Two implementations reproduce the very small high-mode remainder using a relative comparison.

In this outgoing model the mass obeys $\dot\mu=2a^4(1+e-H)F$ with $F\ge0$. The orientation factor stays positive while $1+a^2-\mu/a^2>0$, $1+e>0$ and the Friedmann relation holds. The one-copy example keeps $\mu>0$. At the terminal radius the remaining matter density is positive, so the constraint fixes $\mu_{\rm end}=4-16e_{\rm end}(2+e_{\rm end})<4$. The two target numbers do not match the entire original material, geometric or bulk-wave state. A finite five-dimensional collar with returning waves is a different physical problem.

## Locality and timing

On the single-copy center branch, finite differences at the eight-period solution give

$$
\frac{\partial(a_{\rm end}-2,H_{\rm end})}{\partial(a_0,\mu_0)}
\simeq
\begin{pmatrix}0.95220&0.02168\\ -0.47935&0.23720\end{pmatrix}.
$$

The estimated determinant is 0.23625. The numerical record contains both neighboring trajectories in each coordinate direction. This checks local sensitivity; it does not prove uniqueness of the inverse solution.

With this same launch, four periods give $a=1.99993094$, $H=+0.00415396$. At twelve periods $a=1.99993094$, $H=-0.00415401$. In separate timing tests we solve anew for the initial geometry. The center one-copy roots have $\mu_0=0.10081$ at four periods and $0.13429$ at twelve periods. Their two-copy counterparts have $\mu_0=-3.79885$ and $-3.73192$. Both targeted timing changes preserve the primary sign pattern for the two source angles tested.

## Reproduce

Run `python -I inverse/check.py --input <rectifier-results.json> --output inverse-results.json` from the study directory with NumPy and SciPy. The inverse solver uses the same closed preparation as the main calculation, then independently integrates the open-port equations for shooting and repeats each root at tighter step and tolerance. A separate call to the forward port checks the terminal geometry, high and slow energies, integrated emission, recoil and gravitational work. [Numerical results](results.json) · [Primary preparation](../core/) · [Forward port](../port/)
