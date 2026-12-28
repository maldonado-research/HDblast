## Check in a uniform radial coordinate

[Linear evolution](uniform.py) and [finite mixing](finite_uniform.py) evolve both two-component amplitudes on a uniform radial grid with $Y=(r/e)^{3/2}\psi$ and $\partial_r Y$. They reuse the previous material table, constants and corrected trapezoid routine, advancing total source energy, phase charge and angular momentum $c_Ns^3\alpha'$ instead of differentiating the table. The positive clock speed follows from the energy, including the change in angular gradient energy at launch. Both gravitational constraints and both radial wave equations are solved at every RK4 stage. Each receiver derivative is determined by iterating the characteristic boundary to a scaled change below $2\times10^{-12}$. The step satisfies $\Delta u\max(H/2+\partial_u r)\le0.54\Delta r$ on the moving grid and is capped at 0.00025. For degree five, initial angle $10^{-8}$ and zero extra curvature, tighten the cap to 0.000025 from age 0.35. The larger cap failed when the quartic interaction became stiff. This failure is numerical. The large-seed comparison stops at age 0.50 because the clock interval is finite. The other seed stops at 0.52.

An independent identity compares the radial amplitudes $P,Q$ in degrees seven and $l$, where $\lambda_p=l(l+2)$. The symbols $P,Q$ refer here only to scalar amplitudes. With $S_P,S_Q$ their outward characteristics at the wall, the finite equations imply
$$
\begin{aligned}
 \frac{d}{du}\left[\int_s^R r^3(P\cdot Q_r-Q\cdot P_r)\,dr+c_Ns^3\alpha'\right]
 &=(63-\lambda_p)\left[\int_s^R arP\cdot Q\,dr+c_Ns\cos\alpha\sin\alpha\right]\\
 &\quad-\frac{CR^3(1-\eta)}2(P\cdot S_Q-Q\cdot S_P)_R .
\end{aligned}
$$
Subtract the two radial wave equations after multiplying by the opposite amplitude and integrate by parts. At the moving emitter, the lower boundary contributes $-s^3L\cdot(Q\cos\alpha-P\sin\alpha)_s$. The angular momentum equation cancels this term. At the receiver, combine the endpoint motion with the characteristic condition. For a linear perturbation, replace $Q$ by the perturbed amplitude, $\alpha'$ by $z'$ and $\cos\alpha\sin\alpha$ by $z$. The identity checks radial evolution and the interaction with the source. It does not assert a conserved charge between distinct angular degrees. As an additional control the linear solver repeats degree seven with the wave and pattern co-rotating, which must give $z=1$ and $Q=P$.
