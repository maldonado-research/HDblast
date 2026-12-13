# What if the subtraction follows the moving mass?

**A changing subtraction can assign positive electric work to a completed pulse even when the field vanishes at both ends.** The change comes from the local term alone. We quantify this effect on fixed histories. The [static calibration](https://github.com/maldonado-research/HDblast/blob/a61bc8e8b6e4404095de6a3df7db4d2bf9553bb3/research/HDBLAST_AFTER_CONTACT_20261213/calibration.md) holds both coefficients at their contact values and has no such term.

## Energy balance

Use conformal time, $m=\mu\alpha$, fixed canonical momentum radius $K>0$, electric amplitudes $y$ and the [finite local energy identity](https://github.com/maldonado-research/HDblast/blob/a61bc8e8b6e4404095de6a3df7db4d2bf9553bb3/research/HDBLAST_INITIAL_STATE_20261213/logshell.md) $D'=y\cdot\mathcal J+\alpha'M$. As a diagnostic, evaluate the two static coefficients at each current mass. Set
$$
 a_q=\frac{q^2}{6\pi^2},\qquad x=\frac K{\sqrt{K^2+m^2}},\qquad L=\operatorname{asinh}(K/m),\qquad q=.303,
$$
$$
 Z_E=a_q(L-x+x^3/6),\qquad Z_m=a_q(L-x-x^3/3).
$$
Insert these time-dependent coefficients into the same expressions for energy and sources,
$$
 \widetilde D=D-Z_E |y|^2/2-3 Z_m(m')^2/4,\quad
 \widetilde{\mathcal J}=\mathcal J-Z_E y',\quad
 \widetilde M=M-\tfrac32 Z_m\mu m'' .
$$
The product rule then gives a discrepancy
$$
 \mathcal B=\widetilde D'-y\cdot\widetilde{\mathcal J}-\alpha'\widetilde M
 =-\tfrac12 Z_E'|y|^2-\tfrac34 Z_m'(m')^2.
$$
The extra terms must be accounted for if one changes the prescription. The sign of $\mathcal B$ by itself says nothing about entropy production.

## How large can the discrepancy be?

Differentiating $L,x$ with respect to $\ln m$ gives $-x,-x(1-x^2)$ respectively. Hence
$$
 \frac{d Z_E}{d\ln m}=-a_q\,x^3(3-x^2)/2,\qquad
 \frac{d Z_m}{d\ln m}=-a_q\,x^5.
$$
Both factors multiplying $-a_q$ increase from zero to one on $0\le x\le1$. On any contracting history starting at $\alpha=1$ and staying above $.9999$, both coefficients increase by at most $a_q\log(1/.9999)<1.56\times10^{-7}$. Thus on every such interval
$$
 0\le-\int\mathcal B\,d\eta\le
 1.56\times10^{-7}\left(\tfrac12\sup |y|^2+\tfrac34\sup |m'|^2\right).
$$
This bound uses monotone contraction. With repeated changes of direction one can replace the logarithmic change by the total variation of $\ln m$. The estimate compares expressions along a given trajectory. It does not guarantee that a modified gravity and current model would follow that trajectory.

## An example with zero net impulse

Take $0\le\eta\le T$, $y=Y\sin(2\pi\eta/T)$ for a constant nonzero vector $Y$, and $\alpha=\exp(-d\eta/T)$ with $d=10^{-4}$. This is a prescribed path. The electric field vanishes at both ends, and $\int y\,d\eta=0$. For any constant subtraction the electric work would be unchanged on this path. With the moving coefficient, its change from the raw electric work is
$$
 \Delta W_E=-\int_0^T Z_E y\cdot y'\,d\eta
 =\tfrac12\int_0^T Z_E'|y|^2\,d\eta>0 .
$$
For $K\ge4\times10^6$ and $0<\mu<.28612$, $1-x<6\times10^{-15}$, so $1-2\times10^{-14}<x^3(3-x^2)/2\le1$. The time average of the squared sine is $1/2$. Therefore
$$
 7.75\times10^{-8}<\frac{\Delta W_E}{|Y|^2/2}<7.76\times10^{-8}.
$$
The denominator is **peak** electric energy. This is an example of an accounting effect. No particle yield or heating follows. [Rational checks](moving.py) verify the coefficients and margins.

## Methodological comparisons and scope

* A [variable current response](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/cc46c81000db55e21b652f124db2659a605b6de1/checkpoint_2026_12_12/autonomous/ARCHIVE.md#L13-L23) gives a related product-rule term when the storage coefficient changes. A [different driven receiver](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/cc46c81000db55e21b652f124db2659a605b6de1/checkpoint_2026_12_12/drive/BOUND.md#L5-L53) separates usable energy from a bath before bounding the response at every time. Its material assumptions and numerical bounds do not transfer to the Dirac calculation.
* A [rotating surface example](https://github.com/maldonado-research/black-holes-hrf/blob/503c25f849cb7a837d96a281ba1780f99b6be7e2/research/boundary/MODEL.md#L82-L91) distinguishes true absorption from power missed by projecting onto a restricted set of outgoing modes. Likewise energy missing from a small set of waves requires an independent energy balance before it can be attributed to heat. The models differ and the projects share an author.

On 13 December 2026 the public Zenodo [creator query](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&all_versions=true&size=25&sort=mostrecent) returned 162 distinct versions. The [ORCID query](https://zenodo.org/api/records?q=metadata.creators.person_or_org.identifiers.identifier%3A%220009-0009-3937-6527%22&all_versions=true&size=25&sort=mostrecent) returned 152, all in the creator set. Both gave the same nine latest records. The only addition since the [previous inventory](https://github.com/maldonado-research/HDblast/blob/a61bc8e8b6e4404095de6a3df7db4d2bf9553bb3/research/HDBLAST_AFTER_CONTACT_20261213/related.md) was [that edition](https://doi.org/10.5281/zenodo.25144818). We reviewed metadata and screened six related GitHub project overviews. This comparison provides no independent observational evidence.
