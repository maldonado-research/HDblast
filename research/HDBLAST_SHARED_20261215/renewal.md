# Reconstructing the full distribution from waiting times

[Study guide](README.md) · [Independent calculation](renewal.py)

A fresh empty sink gives a useful count. Once filled, it never returns a
particle. The time between successive transfers has a simple distribution,
even when the shared boson can be reabsorbed. This gives an independent
way to calculate the entire boson marginal. It also distinguishes two
limits. Weak mixing over many steps produces a geometric law. At a fixed
resonant angle, much later steps concentrate at a finite occupation.

## 1. One waiting time

Use independent fresh donors of occupation probability $f$ and independent
empty sinks. The drain probability per occupied lepton is $s$.
Start from $m=\ell=0$, where $m$ counts bosons and $\ell\in\{0,1\}$ is
the shared lepton occupation. The rotation acts before each drain.
This calculation uses the population dynamics after tracing out each
fresh donor and sink. It assumes no incoming coherences or recycled modes.

The index $j=m-\ell$ counts filled sinks. The conversion conserves $j$ and
a successful drain raises it by one. At fixed $j$ use the ordered states
$(m,\ell)=(j,0),(j+1,1)$. Define

$$
 r=r_j=\sin^2(\theta\sqrt{j+1}),\qquad p=fr,\qquad b=(1-f)r .
$$

The matrix of probabilities to stay at this level, with the starting state
on the row, and the column of probabilities to leave it are

$$
 A=\begin{pmatrix}1-p&p(1-s)\\ b&(1-b)(1-s)\end{pmatrix},
 \qquad d=s\binom{p}{1-b}.
$$

After a drain the next level always starts with $\ell=0$.
Consequently the successive waiting times are independent, though
their distributions vary with $j$. For $f,s,r>0$ the generating
function of the number of steps to the next drain is

$$
 H_j(z)=z(1,0)(I-zA)^{-1}d
 =\frac{frsz}{[1-(1-r)z][1-(1-s)z]-(1-f)rsz}.
$$

Let $F(q)$ denote the number of failures before a success of probability
$q$, with probabilities $q(1-q)^n$ for $n\ge0$. At $f=1$ the waiting time
has the law $1+F(r)+F(s)$. For general $f$ write $H_j^{(1)}$ for that
first generating function. Then

$$
 H_j=\frac{f H_j^{(1)}}{1-(1-f)H_j^{(1)}}.
$$

Thus the wait has the law of a sum of $1+F(f)$ independent copies of
$1+F(r)+F(s)$, with all draws independent. This distributional identity
does not identify the failure draws with particular microscopic
events. Writing $a_j=1/r+1/s-1$, the mean and variance of the wait are

$$
 \frac{a_j}{f},\qquad
 \frac{1}{f}\left(\frac{1-r}{r^2}+\frac{1-s}{s^2}\right)
 +\frac{1-f}{f^2}a_j^2.
$$

## 2. Recovering bosons as well as sinks

Write $T_k$ for the time of the $k$th drain. Its generating function is
$\prod_{j=0}^{k-1}H_j$. At the end of step $N$,

$$
 \Pr(j_N\ge k)=\Pr(T_k\le N),\qquad
 \Pr(m_N\ge k)=\Pr(T_k\le N)+\frac{1-s}{s}\Pr(T_k=N).
$$

The extra mass is precisely the event $j_N=k-1,\ell_N=1$. Just before
the last sink, being at level $k-1$ with an occupied lepton can lead
either to this event or to a drain at step $N$, in proportions $1-s$
and $s$. This also recovers their joint distribution since
$m_N-j_N\in\{0,1\}$.

An equivalent rule omits the final $F(s)$ in the random sum for $T_k$,
giving a variable $\widehat T_k$.
Indeed, summing the boson tail over $N$ with weights $z^N$ gives

$$
 \frac{1}{1-z}\frac{1-(1-s)z}{s}\prod_{j=0}^{k-1}H_j(z).
$$

The second factor cancels the generating function of that last
failure count. Hence $\Pr(m_N\ge k)=\Pr(\widehat T_k\le N)$.
With reabsorption, $\widehat T_k$ need not be a first visit to $m=k$
in the physical history. This formula concerns the marginal at readout.

It follows that both counts are stochastically increasing in $N$, $f$
and $s$ separately. For each fixed $k$ couple the geometric variables by
common uniform draws. Increasing $f$ shortens each sum, and increasing
$s$ reduces each retained sink wait. In the last level use one fewer
sink wait than conversion waits. This proves the ordering even though
individual boson trajectories can decrease.

At $s=0$ all sinks stay empty. Only $m=\ell=0,1$ are possible,
with $\Pr(m_N=1)=f[1-(1-r_0)^N]$ from the two-state recursion.
This also follows by taking $s$ down to zero at fixed $N$.
At $f=0$ both counts vanish. A zero $r_j$ blocks all higher levels.

## 3. Independent numerical check

Run **python3 -I -B renewal.py** with NumPy. It uses $\theta=\pi/64$
and $N=1000$. To evaluate the generating function with nonnegative
coefficients, let $q_1,q_2$ have sum $r+s-(1-f)rs$ and product $frs$.
They lie in $(0,1]$ for positive inputs. The discriminant is
$(r-s)^2+2c(2-r-s)+c^2$ with $c=(1-f)rs$.
The two complementary roots $1-q_i$ have nonnegative sum and product
$(1-r)(1-s)$. Factoring the denominator now gives the waiting law
$1+F(q_1)+F(q_2)$, including coincident roots.

The script multiplies the waiting-time polynomials by convolution and
drops powers above $N$, which cannot affect earlier coefficients.
The formulas are exact. The reported calculations use floating point
and tiny tails can underflow. The functions `tails(f, s, N)` and `marginal(f, s, N)`
return boson and filled-sink arrays, in that order. Tail entry $k$ includes
equality. Subtracting adjacent entries gives the probability at $k$.

| Donor $f$ | Drain $s$ | Mean bosons | Mean filled sinks | Probability of zero bosons |
|---:|---:|---:|---:|---:|
| 0.5 | 0 | 0.455117 | 0 | 0.544883 |
| 0.5 | 0.001 | 0.627464 | 0.262750 | 0.478574 |
| 0.5 | 0.01 | 1.313820 | 1.157323 | 0.340740 |
| 0.5 | 0.1 | 2.094554 | 2.064712 | 0.303734 |
| 0.5 | 1 | 2.324429 | 2.324429 | 0.299829 |
| 1 | 0 | 0.910233 | 0 | 0.089767 |
| 1 | 0.001 | 1.318823 | 0.543991 | 0.089767 |
| 1 | 0.01 | 3.337707 | 2.892800 | 0.089767 |
| 1 | 0.1 | 7.428826 | 7.288968 | 0.089767 |
| 1 | 1 | 9.943538 | 9.943538 | 0.089767 |

## 4. How a geometric distribution arises during growth

Fix $f,s>0$. Take $\theta\to0$ with $N\theta^2\to\tau<\infty$.
For each fixed $j$, $r_j/\theta^2\to j+1$. In $H_j$ substitute
$z=\exp(-u\theta^2)$, $u\ge0$. The limit is
$f(j+1)/[u+f(j+1)]$, the Laplace transform of an exponential wait
with rate $f(j+1)$. Omitting the final sink wait has no effect in this
limit. For fixed $k$, the sum of these $k$ independent exponential
waits has the law of the maximum of $k$ independent rate-$f$
exponentials, by successive spacings of their order statistics.
Thus both tails converge to $(1-e^{-f\tau})^k$ and

$$
 \Pr(m_N=j)\ \longrightarrow\ e^{-f\tau}(1-e^{-f\tau})^j.
$$

The mean converges to $e^{f\tau}-1$. To control this and higher moments,
take $A_p(m)=(m+1)\cdots(m+p)$ for any positive integer $p$.
An increase of one adds $pA_p(m)/(m+1)$ and has conditional probability
at most $f\theta^2(m+1)$. A decrease only lowers $A_p$.
Iteration gives $\mathbb E A_p(m_N)\le p!\exp(pfN\theta^2)$.
Using an order higher than the desired moment gives uniform integrability.

The limit has the same marginal as a thermal harmonic oscillator.
Here it arises from successive births starting from zero with fresh
donors and empty sinks. It does not establish equilibration, a common
temperature or detailed balance. The calculation assumes fixed positive
$s$. The zero-drain result already shows why the order of limits matters.

## 5. The much later trapping time

For the specified angle, $r_{4095}=0$ and all earlier rates are positive.
For fixed $s,f>0$, the process therefore reaches $m=j=4095$ with empty
shared lepton almost surely and remains there. The finite mean of each
earlier waiting time suffices. The geometric law above concerns a different
limit.

More generally set $\theta=\pi/\sqrt M$ for integers $M\to\infty$,
still fixing $s,f>0$. The time to complete $M-1$ successful drains satisfies

$$
 \frac{f T_{M-1}}{M^2}\ \Longrightarrow\
 \sum_{i=1}^\infty X_i,\qquad
 X_i\ \text{independent exponentials of rate }\pi^2 i^2/4 .
$$

For the level with $j+1=M-i$ and fixed $i\ge1$,
$M^2r_j\to\pi^2 i^2/4$. Substitution of $z=\exp(-uf/M^2)$ in $H_j$
gives the stated exponential limit. To justify summing, use
$\sin(\pi x)\ge2\min(x,1-x)$ on $[0,1]$. With $k=j+1\le M/2$
this gives $r_j\ge4(\sqrt2-1)^2 k/M$. For $M/2<k<M$ it gives
$r_j\ge(M-k)^2/M^2$. The scaled mean from the first half is
$O((\log M)/M)$. In the second half the mean beyond any fixed final
$J$ levels is at most $\sum_{i>J}i^{-2}+O(1/M)$.
These tails vanish in the successive limits. The variance formula gives
the same control with squared reciprocal bounds because $s,f$ are fixed
and waits are independent. Hence the first two moments converge as well.

The limit has mean $2/3$, variance $8/45$ and Laplace transform
$2\sqrt u/\sinh(2\sqrt u)$ by Euler's product for the sine.
For $f=1/2,s=0.01,M=4096$ the exact finite-sum formulas give scaled
mean about 0.69055 and variance about 0.17773. This waiting-time
prediction is for an ideal sequence of resonant rotations. It neither
derives a cosmological rate nor assumes that exact zeros survive disorder.
