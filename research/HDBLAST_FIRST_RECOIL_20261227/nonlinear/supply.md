# How much power can a single multiplet obtain?

[Coupled solution](README.md) · [Thermal assumptions](../tail.md) · [Bounds](bounds.py)

[A sharper calculation](capacity.md) raises the minimum count to 244 and the highest required index to 176806. The shorter estimates below suffice to exclude a single degree.

The feedback law fixes the scalar current. Can a passive device realize it from the previous thermal inputs without moving power between angular degrees? **Even the best single degree fails an energy test alone.** This test ignores all costs of the controller.

Through $T=0.1$ the required energy per area exceeds $0.189\int_0^T w\,du=0.00945$. The mean required power exceeds 0.0945. Assume no stored radiation initially, no extra active work and no transfer between degrees. Include all $n^2$ independent hot inputs at index $n$ at the [upper temperature](../tail.md), with $D=e\Theta=2538000$, $C<4500$ and $I_4=24\zeta(5)>24.88$. Grant unit transmission and ignore the threshold in the integral. Then
$$
 \mathcal P_n\le\frac{3C n^2}{I_4 D^3}\int_0^\infty\frac{x\,dx}{\exp x-1}
 <5.46\times10^{-17}n^2 .
$$
For $n=3$ the required mean power is **over $1.9\times10^{14}$ times** this allowance. Even all indices through 173000 combined fall short. A device fed by many other indices and concentrating their energy into the chosen multiplet violates the separate budgets. It would need to account for angular momentum, entropy, control work and pressure.

There is also an index-independent test. In the actual integration range $\sqrt{n^2-1}\le Dx$, hence $n^2\le D^2 x^2+1$. With $I_1=\pi^2/6$ and $I_3=\pi^4/15$ this gives
$$
 \mathcal P_n\le\frac{3C}{I_4D}\left(I_3+\frac{I_1}{D^2}\right)<0.001389 .
$$
Even 68 optimally supplied indices would give less than 0.0945 total. Thus **at least 69 distinct indices** and **at least one above 173000** are necessary under these assumptions. These are loose lower bounds, independent of the response of gravity, any phase correlation or a common turn-on envelope. They are insufficient to show that a broader source would work.

The shell already has a large work store at onset in the ideal pressure model. Using that store directly to power a coherent drive is a different physical proposal from passive thermal scattering. The work store is part of $\Sigma$ and cannot also be counted as an additional independent energy supply.
