# Source variation test specified before running the grid

The two archived mode mixtures were used to design the response. Both have already been seen to turn around with the selected coupling. They cannot serve as independent predictions. The following is a prospective numerical stress test of the fixed response to other model inputs. It does not use new measurements.

Keep each emitter's total initial energy, two oscillator frequencies, damping, donor and receiver geometry, and the transfer law in [the live solver](../live/check.py). The wall starts empty. For every trial use the same potential, unit friction and the same dimensionless gain 95, scale 69, regularization 0.1 and zero orthogonal power.

Let the two initial displacement coordinates be the cosine and sine of the angle. Start both velocity coordinates at zero. Set

$$
\theta(f)=\theta_{\rm center}+f(\theta_{\rm offset}-\theta_{\rm center})
$$

using the center and half_positive angles from the archived oct_mesh rows. Test every quarter step from −1.5 to 2.5 inclusive. Of the 17 cases, 0 and 1 are design controls. Keep all 15 others, including failures. These are prescribed source luminosities and signed drives in the new shell model. They do not rerun the earlier interior preparation, certify admissible formation of these sources or override a failed preparation in another geometry.

The prospective expectation is that all three mixtures strictly between the two design angles reach the crest, clear the shoulder and turn before receiver time 25 after the tail. Report the entire range without presupposing that extrapolations will work. Compare two numerical settings. Classify a reversal below the crest as failure of the first climb. Flag any cases with changes of direction during illumination separately. Retain incomplete histories as unresolved. No retuning after the test.

Other variations of the coupling and loss fraction were explored in selecting controls and are separate from this test.
