# Where does the energy go when the coupling changes?

Changing the old scalar field $\phi$ simultaneously changes the reservoir potential $W$ and the strength of the electromagnetic interaction. Each change contributes to the energy balance. We tested the individual terms directly in the same C++ right-hand side that evolves the bulk and wall. [Native probe](probe.cpp) · [Independent action derivatives](check.py) · [Numerical results](results.json)

For the gated coupling $A=2\lambda qS(\phi)$, the changes from an uncoupled instantaneous state obey

$$
\delta\ddot q=A_q BX,\qquad
\delta\ddot\phi=A_\phi BX,\qquad
\delta\dot D=-B(A_q\dot q+A_\phi\dot\phi).
$$

Here $X$ and $B$ are the wall electric and magnetic fields and $D=kX$. These relations give $\dot q\,\delta\ddot q+\dot\phi\,\delta\ddot\phi+X\,\delta\dot D=0$. For the potential $W=S(\phi)U(q)$, the corresponding work rate is $W_\phi\dot\phi+W_q\dot q$.

We compiled the native solver and sampled both the uncoupled and gated equations at twenty chosen states, with other particle densities set to zero. The samples cover the original rising potential, both later changes in the gauge coupling and potential, and flat intervals. We numerically differentiated independent expressions for $W$, $A$ and $k$ using a small imaginary displacement. For the full energy derivative we combined these independent gradients with the native accelerations, radiation production, electrical displacement and magnetic-field evolution. The calculation checks the shell continuity equation

$$
\dot e+3H(e+p)=2[I^2-(X-I)^2].
$$

Each residual is divided by the larger of one and the sum of the absolute term magnitudes in its comparison. The maximum full-energy discrepancy was $1.60\times10^{-16}$ in these units. Repeating the local energy audit with the reciprocal $\phi$ force omitted produced a peak discrepancy of $0.447$. Omitting the potential-charging term produced $0.353$. These ratios quantify sensitivity to each deletion at the sampled states. The subsequent evolution and the amount of radiation produced require the native trajectory calculations. [Native evolution](../native/)
