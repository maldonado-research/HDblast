# Can a small population of slow particles hide the deficit?

[Launch expansion](onset.md) · [Oblique beams](oblique.md) · [Independent checks](broad.py)

**Under regular collisionless propagation from the empty initial gap, even a broad distribution of massive particles cannot reproduce the specified early stress histories.** The test allows the alternative its own gravity. It compares two boundary clocks, the radii and stress data. No prescription for the angular distribution of the return from the receiver is needed if the receiver energy density is also matched.

## What is compared

Work on one face per unit solid angle, in the outgoing coordinate $u$ equal to proper age on the emitter. The corresponding arrival label on the receiver is fixed by radial light, with $C=d\tau/du$. Use the problem's initial vacuum geometry and the same initial radii $e=1.8$, $R_0=2$, mass parameter 8 and emitter velocity zero. Require the clock map and radii used in the comparison to match or take the following combinations as the prescribed data. In each local wall frame let $E,J,P$ be smooth-side matter energy density, signed outward flux and normal stress. Write $j$ for $J$ at the receiver. Exclude tension, localized wall stress and the cosmological term. Define

$$
 L=s^3J_s,\qquad B=s^3(J_s-P_s),\qquad
 A=C^2R^3(P_R+j)/2,\qquad I=C^2R^3 j^+ ,
$$

where $j^+$ is total positive incident flux on the receiver from the gap. The [wave data](onset.md) obey

$$
 L=L_2 u^2+o(u^2),\quad B=\alpha L_2 u^4+o(u^4),\quad
 L-A=\delta L_2 u^3+o(u^3),\quad E_R-P_R=O(u^6).
$$

Here $L_2>0$, $b_0^2=1+e^2-8/e^2$, $\alpha=(\bar\lambda-9b_0^2/4)/(8e^2)$ and $\delta\simeq2.271744$ for the launch with $\bar\lambda\simeq63$. The emitter angular gradient gives another optional datum,

$$
 s^3(E_s-P_s)/2=\alpha_E L_2 u^4+o(u^4),\qquad
 \alpha_E=\bar\lambda/(8e^2).
$$

Indeed the amplitude starts as $f u^2/2$, $L_2=e^3|f|^2$ and $E_s-P_s$ equals its angular gradient square.

Assume nonnegative, spherically symmetric, freely moving test populations sourcing a regular gap metric through their total stress. Each particle between crossings is causal, follows a geodesic of that metric and conserves its rest mass and angular momentum. There is no initially populated region or interior production. Boundary interactions may absorb and re-emit. Count each emission and each subsequent arrival once, with locally finite energy crossing measures, ordinary matter traces and no extra surface layer riding the boundary. Crossings carrying power must admit this trajectory description. Continuous distributions and discrete beams both qualify. The argument is conditional on a regular solution, including one-sided bounded first metric derivatives on the initial strip, positive lapse, an untrapped gap and smooth timelike walls with bounded acceleration. It proves an obstruction without solving for an alternative that need not exist.

## A bound at the receiver

For a particle with signed normal velocity $v$ in the local frame, its contributions to flux and normal stress per unit energy are $v$ and $v^2$. Consequently

$$
 0\le I-A=\frac{C^2R^3}{2}\int |v|(1-|v|)\,dE
 \le\frac{C^2R^3}{4}(E_R-P_R).
$$

The upper bound follows from $2|v|(1-|v|)\le1-v^2$, also for massive particles. If $E_R-P_R$ has the wave order, the incident luminosity must have **the same cubic deficit** as $A$. For a comparison restricted to flux and normal stress, the difference $I-A$ is an extra freedom. We quantify the cost below.

## Flight time and energy in a dynamic metric

Use $ds^2=-a^2 h\,du^2-2a\,du\,dr+r^2d\Omega_3^2$, with $a(0,r)=1/b_0$ and $h(0,r)=1+r^2-8/r^2$. Let $t$ be the emission label and $d=1-\mu$ where $\mu>0$ is the initial outward **normal velocity**. For a massive particle this includes the speed deficit. Normalize momentum by the emitter-frame energy of this crossing. With normalized rest mass $m_p$, angular momentum magnitude $\ell$ and $X=m_p^2+\ell^2/r^2$,

$$
 m_p^2+\ell^2/s(t)^2=2d-d^2,\qquad
 p^u(t)=d,\qquad K=-p_u,\qquad K(t)=1-a_s s'(t)d .
$$

The two initial momentum identities follow from the wall velocity $(1,s')$ and outward normal $(-1,b)$ with $a_s(b+s')=1$. On the increasing-radius branch, the mass shell and geodesic equation in affine parameter $\xi$ give

$$
 D=K^2-a^2 h X,\qquad
 p^r=\sqrt D/a,\qquad p^u=\frac{X}{K+\sqrt D},\qquad
 \frac{dK}{d\xi}=\tfrac12\partial_u(a^2h)(p^u)^2+a_u p^u p^r .
$$

For small $d$ these imply $p^u=O(d)$, $K=1+O(d)$ and $p^r$ bounded away from zero uniformly. For instance, first restrict to $1/2<K<3/2$. The bound $X=O(d)$ on the compact radial range gives $D$ bounded below and $|dK/dr|\le{\rm const}\,d$, closing the restriction for the whole crossing. The trajectory stays at $u=t+O(d)$ and meets the receiver transversely. Its arrival delay and energy factor are

$$
 \begin{aligned}
 u-t&=\frac{m_p^2(R_0-e)+\ell^2(1/e-1/R_0)}{2b_0}
       +O((t+d)d),\\
 z&=C\,\omega_R/\omega_s=K_R+a_R R'(u)p^u_R=1+O(d).
 \end{aligned}
$$

The first equation integrates $du/dr=aX/[\sqrt D(K+\sqrt D)]$, using $a=1/b_0+O(t+d)$ and endpoint shifts $O(t+d)$. The second contracts momentum with the receiver velocity $(1,R')/C$. In particular the redshift estimate does not assume conserved coordinate energy. Thus $u-t\le (K_*+o(1))d$ with

$$
 K_*=\frac{R_0-e}{b_0}\quad\text{for arbitrary masses},\qquad
 K_*=\frac{e^2(1/e-1/R_0)}{b_0}\quad\text{for massless particles only}.
$$

These estimates hold jointly as $t,d\to0$. Only nearly radial fast rays use this expansion.

## First proof with the full emitter stress

Fix a short window $0\le u\le U$ and let $w(u)=(U-u)_+$. Let $dF$ be the positive emitter-frame energy crossing outward, including area $s^3$ and the proper time element $dt$. For each ray hitting the receiver the contribution to $I(u)du$ is the image of $z\,dF$ under its arrival map. Indeed the received energy contributes to $R^3 j^+d\tau$, and multiplication by $C$ gives $I\,du$. Spherical symmetry permits counting over the sphere and dividing by its solid angle. This step requires no invertible map or slowly varying angular profile.

For an upper bound on $\int_0^U w(L-I)du$, drop all negative source returns from $L$ and count only first hits from the emitter in $I$. For $d\le\sqrt U$, the loss per emitted energy is at most

$$
 w(t)-z w(u)\le (u-t)+O(Ud)\le(K_*+o(1))d .
$$

If the hit is later than $U$, use $w(u)=0$. For $d>\sqrt U$, discard the hit entirely. The loss is then at most $U\le\sqrt U\,d$, even for a ray turning back. All bounds are uniform. At the source $\mu(1-\mu)\le(1-\mu^2)/2$, so $\int d\,dF\le\int_0^U s^3(E_s-P_s)dt/2$, including possible inward populations on the right. It follows that

$$
 \int_0^U w(L-I)du\le K_*\alpha_E L_2 U^5/5+o(U^5).
$$

The wave requirement with matched receiver stress gives $\delta L_2 U^5/20+o(U^5)$. This would require $\delta\le4K_*\alpha_E$. Even the larger massive-particle bound is only about **1.46118**.

## Second proof using only the net emitter flux and pressure

One can dispense with the emitter energy density. Use $w^2/2$ as the weight for $L-I$ and pair each short return to the emitter with its preceding emission. In a sufficiently short window no receiver signal can reach the emitter. For example, causal curves with $du>0$ satisfy $dr/du\ge-ah/2$ across the finite initial gap. All inward crossings at the emitter therefore have partners by the empty-gap assumption. Assume the finite crossing measures count every such segment, including any repeated emissions.

For any emitted segment without a return to the emitter by $U$, the preceding estimates bound its loss per emitted energy by $(K_*+o(1))w(t)d$. Indeed $(w(t)^2-w(u)^2)/2\le w(t)(u-t)$, the redshift correction is $O(w(t)^2d)$ and for broad directions $w(t)^2/2\le w(t)\sqrt U\,d/2$. Its contribution to $\int w B\,du$ is exactly $w(t)d$ per emitted energy.

For a short emitter-to-emitter segment let $t'=t+\Delta\le U$, $z_s$ be the ratio of return to emitted energy and $\mu'$ the absolute inward velocity at return. Uniformly on such segments,

$$
 \mu,\mu'=O(\Delta),\qquad z_s=1+O(\Delta).
$$

To see this, take $T=u+\gamma(r-e)$ with a fixed sufficiently small positive $\gamma$. Its gradient is timelike since $g^{TT}=-2\gamma/a+\gamma^2 h<0$. Both endpoints lie on the emitter and their $T$ separation is $O(\Delta)$. Coordinate velocities in this time are uniformly bounded for causal curves on the compact strip. The geodesic equation in regular local charts gives bounded coordinate accelerations and bounded $d\log p^T/dT$. The function $r-s(u)$ vanishes at both endpoints, so its $T$ derivative is $O(\Delta)$ at each by Rolle's theorem. There the derivative is $(b+s')v\omega/p^T$ with signed normal velocity $v$ and local energy $\omega$. The factors $b+s'$ and $\omega/p^T$ stay positive and bounded away from zero. Extending the emitter velocity smoothly within the strip gives the same bounded logarithmic derivative for local energy, proving the energy estimate.

Write $w=w(t)$ and $w'=w(t')$ just in the next display. The paired contributions per emitted energy satisfy

$$
 \begin{aligned}
 \int w B\,du\ \text{from the pair}&=w(1-\mu)-z_s w'(1+\mu')
   =\Delta[1+O(U)],\\
 \int w^2 L\,du/2\ \text{from the pair}&=(w^2-z_s w'^2)/2
   \le O(U)\Delta .
 \end{aligned}
$$

Thus every pair has nonnegative weighted budget for small $U$ and its loss is covered by the same bound. Summation gives

$$
 \int_0^U \frac{w^2}{2}(L-I)du
 \le(K_*+o(1))\int_0^U w B\,du
 =K_*\alpha L_2 U^6/30+o(U^6).
$$

The required coefficient on the left is $\delta L_2/120$. Consequently matching the receiver stress requires $\delta\le4K_*\alpha$. This ceiling is about **1.36876** for arbitrary masses and **1.23189** for massless particles.

## The price of matching fewer quantities

If only $A$ is matched at the receiver, $I$ may be larger. The receiver inequality and second proof imply

$$
 \liminf_{U\downarrow0}
 \frac{\int_0^U w^2 C^2R^3(E_R-P_R)\,du}
      {\int_0^U w^2 u L\,du}
 \ge4(\delta-4K_*\alpha).
$$

The right side exceeds 3.61 for the modeled launch even allowing massive particles. The wave ratio tends to zero. This is a weighted short-window distinction. It does not identify a pointwise minimum or a finite instrument tolerance. It uses more data than the trajectory of the receiver alone. In particular the one-sided energy density or a substitute probe is needed to apply this version. Interior collisions, creation, conversion into a coherent field, additional stresses or earlier populations invalidate the transport proof. Internal charges that simply ride geodesics do not change it.

## An ideal depth measurement of the missing energy

The [two-reflector experiment](../HDBLAST_ECHO_TEST_20261230/witness.md) gives another way to determine $E_R$. Write $\mathcal C=R_{nini}$ for the normal-angular sectional curvature, leaving $C$ for the clock factor. In the local orthonormal wall frame the three purely angular sectional curvatures are $M-1$ with $M=m_R/R^4=k^2+1/R^2+1-\sigma^2$, $k=d\log R/d\tau$ and $\sigma=9/8+\rho$. Here $\rho$ is the surface energy density above tension. The time-time Einstein tensor is the sum of the six purely spatial sectional curvatures, so

$$
 6E_R=3\mathcal C+3(M-1)+6,\qquad 2E_R=1+M+\mathcal C .
$$

Assume additionally that the two models have the same histories of radius, surface density and surface pressure, hence the same junction data, $M$ and $P_R$, and the same clock map. Use the earlier experiment's **inward** radar depth $d_i$ and its midpoint time $T$ elapsed since launch at label $u$. Take the difference $\Delta$ as particle model minus wave at equal $T$. Both models then use the same reference metric. For radial launch speed $1/2$ and squared tangential speeds $Q_1=0,Q_2=1/2$, the trajectory expansion in that experiment gives

$$
 \lim_{T\downarrow0}\frac{\Delta d_i}{T^3}
 =-\frac{1}{12}\left(\tfrac34\Delta R_{0n0n}+Q_i\Delta\mathcal C\right).
$$

Thus the independent depth contrast $D_3(u)=\lim_{T\downarrow0}\Delta(d_2-d_1)/T^3$ equals $-\Delta\mathcal C/24=-\Delta(E_R-P_R)/12$. For the second proof's emitter conditions we obtain

$$
 \limsup_{U\downarrow0}
 \frac{\int_0^U w^2 C^2R^3 D_3(u)\,du}
      {\int_0^U w^2 u L\,du}
 \le -\frac{\delta-4K_*\alpha}{3}.
$$

The upper bound is about $-0.3010$ allowing masses for the modeled launch. This is a necessary consequence for an alternative matching those shell histories. It uses smooth one-sided probe trajectories, the probe and flash assumptions of the earlier experiment and the depth limit **at each fixed positive launch label first**. It supplies no joint limit with a shrinking probe flight time and no noise bound.

Run **python3 -IB broad.py**. The script checks the constants, the two weighted comparisons, a receiver moment bound, a short return estimate and flight delay coefficients. Its vacuum geodesic integrations are controls for the expansion. The regularity and crossing assumptions remain mathematical hypotheses.
