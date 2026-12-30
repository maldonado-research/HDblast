# Which part of the odd response needs fourth-level coherence?

[Study](README.md) · [Odd response](odd.md) · [Reproduction](high.py)

The [probability coefficient](odd.md) has a Fourier component that isolates a joint pair moment. The moment is sensitive to coherence between fourth-level occupation sectors. It can be nonzero even for the release control. In this four-level model there is a way to extract its magnitude without knowing the common free delay, provided one can repeat the preparation and apply specific phase rotations.

## A frequency selection rule

Write $V_I(t)=\sum_w V_w e^{iwt}$ for the free evolution of the quartic. In each channel $w$ is a sum of four signed mode frequencies. With $F_w=\int_0^1 g(x)e^{iwTx}\,dx$, the coefficient at delay frequency $k$ is

$$
z_k(T)=\sum_{j-w=k}\overline{F_w}F_j
 \left\langle V_w^\dagger P V_j\right\rangle,
\qquad
C_T(d)=\sum_k z_k(T)e^{ikd}.
$$

Here $P$ projects onto odd counts in both multiplets 2 and 4. The expectation uses the released state, tracing over the pump. Only equal channels contribute across the two vertices by orthogonality of their [angular ranks](odd.md). The table gives absolute upper bounds on the frequencies.

| Channel | $w$ | $k$ | $k$ for a state commuting with $N_4$ | Phase frequency below |
|---|---:|---:|---:|---:|
| 1234 | 10 | 20 | 12 | 6 |
| 2224 | 10 | 20 | 12 | 10 |
| 2334 | 12 | 24 | 16 | 6 |
| 2444 | 14 | 28 | 4 | 14 |

Only even $k$ occur. The signed differences within each channel also exclude $|k|=22,26$. If the joint state commutes with free number $N_4$, the two vertices must change $N_4$ by the same amount. Removing all fourth-level frequencies from the difference gives the tighter bounds. Thus a nonzero term at $|k|>16$ certifies coherence between different fourth-level counts under these assumptions. A diagonal fourth-level marginal alone does not imply that the joint state commutes with $N_4$.

## Exact pair moment

Only the 2444 channel at $w=-14$, $j=14$ contributes to $z_{28}$. Its all-creation vertex $A$ takes the prepared state into the range of $P$. Its all-annihilation vertex is $A^\dagger$. Consequently $z_{28}=F_{14}^2\langle A^2\rangle$. The square retains the phase of the pulse.

Write $b_{ni}$ for annihilators at the **physical** free frequencies, and $S_n^\dagger=\sum_i(b_{ni}^\dagger)^2$. Then

$$
 A=\frac{\sum_{i,j,k,l} L_{i;jkl}\, b_{2i}^\dagger b_{4j}^\dagger
 b_{4k}^\dagger b_{4l}^\dagger}{\sqrt{4}(\sqrt{8})^3},
 \qquad \|L\|^2=4096.
$$

The real angular tensor $L$ includes the four permutations. In a separately radial state one can average the creator products over rotations in dimensions 4 and 16. In dimension $D$, averaging $2r$ commuting components gives the sum over index pairings times $(S^\dagger)^r/[D(D+2)\cdots(D+2r-2)]$. Rotational symmetry fixes the pairing tensor and contracting indices fixes this normalization. Tracelessness of $L$ eliminates every pairing internal to a single vertex. The remaining $3!$ contractions give

$$
 \boxed{\displaystyle
 z_{28}(T)=\frac{F_{14}(T)^2}{1920}
 \left\langle S_2^\dagger (S_4^\dagger)^3\right\rangle},
 \qquad
 \frac{4096\cdot 3!}{4\cdot 8^3\cdot4\cdot16\cdot18\cdot20}=\frac1{1920}.
$$

This moment connects sectors differing by two quanta at level two and six at level four. It vanishes if either corresponding number is dephased, yet a product of independently squeezed states can produce it. It diagnoses a particular coherence. It cannot establish entanglement, thermalization, or a blast origin. A zero reading cannot imply an empty fourth level.

## A possible test with repeated preparations

Introduce an ideal rotation $U_\varphi=\exp[-i\varphi(N_2+2N_4)]$ before the probe. It commutes with free evolution and shifts the free coordinates of levels two and four by $\varphi/2$ in time, holding levels one and three fixed. Each vertex has phase charge at most $l_2+2l_4$ in magnitude. Within a channel the difference of two charges is even. Its largest possible value 14 is unique to the same extreme pair giving $k=28$.

For $\varphi_j=j\pi/15$, discrete Fourier orthogonality gives

$$
 \frac1{15}\sum_{j=0}^{14}e^{-14i\varphi_j}
 C_T(d,\varphi_j)=e^{28id}z_{28}(T).
$$

Indeed dividing the even phase frequencies by two gives the 15 distinct residues from $-7$ to $7$. Taking the absolute value removes the **common** delay. Dividing by $|F_{14}(T)|^2$ when nonzero should then give the same result for both probe durations. This is a consistency test of the assumed dynamics. Variation of delay or state between rotations can spoil it.

A uniform absolute error $\epsilon$ on each input coefficient changes the extracted magnitude by at most $\epsilon$. For $m$ independent binary measurements per phase with probabilities $p_j$, replacing each coefficient by its empirical probability divided by $\theta^2$ gives complex mean-square statistical fluctuation $\sum_j p_j(1-p_j)/(225m\theta^4)$. This typically grows as $1/(m\theta^2)$ near zero area. Finite-area bias is separate. The rotations preserve free energy but the model supplies no device, cost or time budget for implementing them. The proposal is a diagnostic for a repeatable simulation or controlled analogue. Higher orders, additional levels or a nonradial preparation would require a new analysis.

## Checks

Run **python3 -IB high.py**. The script extracts the term from time-domain quadrature at 15 phases for delays 0 and 0.143, compares it with the signed-frequency expansion for both durations, and tests the earlier empty-level limit. With a regenerated launch cache, **OPENBLAS_NUM_THREADS=1 python3 -IB high.py CACHE** adds a direct pair-moment comparison using NumPy.

For this independent calculation let $a$ annihilate the launch reference oscillator at $f_n$, so $b^\dagger=\alpha a^\dagger+\beta a$, with $\alpha,\beta=(\sqrt{n/f_n}\pm\sqrt{f_n/n})/2$ respectively. If $Q^\dagger=\sum_i(a_i^\dagger)^2$, then on radial reference states with pair index $r$,

$$
 S_n^\dagger=\alpha^2 Q^\dagger+\beta^2 Q+\alpha\beta(4r+D_n),
 \qquad
 \langle r|Q|r+1\rangle=2\sqrt{(r+1)(r+D_n/2)} .
$$

The script adds rows for all possible intermediate steps before taking matrix powers and projecting back to the launch grid. The agreement tests the two response calculations on the supplied states. Accuracy of the launch states themselves remains a separate numerical question.

## What if the delay changes from shot to shot?

Suppose the delay is drawn from the **same** probability law at every phase with an otherwise fixed preparation. The phase sum on averaged data returns $z_{28}\int e^{28id}\,d\mu(d)$. For a law supported on an interval of width $w\le\pi/28$, center the arc by removing the phase at its midpoint. The real part of each phasor is then at least $\cos(14w)$. The measured magnitude is at least $|z_{28}|\cos(14w)$, with equality for half the weight at each endpoint. At width $\pi/28$ a distribution on two opposite phases can erase the signal entirely.

Every upper witness in the [two-qubit test](pairs.md) has width below 0.11037, less than $\pi/28$. Thus even that explicit distribution which makes the filtered state separable retains at least 2.5 percent of the full signal in the weak response. These are different measurements on separate preparations. The coherence connects sectors outside the two-qubit filter. No conclusion follows about separability of the full field after that averaging.
