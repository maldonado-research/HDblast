# Distinguishing the two signals with an uncalibrated readout

Suppose a calculation or a hypothetical instrument can report the [dimensionless shell combination](model.md) $X=\widetilde E-H$. Can we tell which of the two archived signals arrived if the instrument also has an unknown positive gain, an arbitrary zero level and linear drift?

**Four readings suffice under the following deterministic error model.** The test permits any of the finite wave bases and either helicity in the contraction result. The two input labels refer to prescribed functions. A successful label test cannot tell whether a higher-dimensional event produced the functions.

## Data and nuisance terms

Write $k=(0,100,204,800)$ for nominal times in thousands of units of $s=\lambda t$. Anchor the first reading at contact. The other three true times can each differ by up to 1000 units from their nominal times. Repeating the [shell calculation](model.py) at the edges of each time interval gives the bounds below. The [checker](contrast.py) uses monotonicity of $X$, both archived resolutions and outward rounding. Each interval is in units of $10^{-8}$.

| Nominal $s$ | Signal 0 | Signal 1 |
|---:|---:|---:|
| 0 | 4530 to 4533 | 4530 to 4533 |
| 100000 | 167797 to 175380 | 259706 to 268195 |
| 204000 | 926733 to 947060 | 929165 to 946647 |
| 800000 | 2605697 to 2609388 | 2609225 to 2613029 |

Denote the product of the four closed intervals, rescaled to model units, by $B_i$ for label $i$. Allow all combinations within a box, including ones that may never occur together. A reading vector obeys
$$
 d=G(v+e)+A\mathbf1+B k,\qquad v\in B_i,\quad G>0,\qquad \max_j|e_j|\le E .
$$
Here $G,A,B$ are constant across one set of four readings. Drift is affine in the **reported clock**. A drift evaluated at uncertain true times would require including its residual in $e$. The error budget is in input units, before gain. Without a floor on the gain there is no uniform tolerance to fixed nonzero noise in output units.

## A simple implementation

Apply weights $(-11879,10000,4200,-2321)/28400$ to the four readings in order. Their sum and their dot product with $k$ vanish. Their absolute values sum to one. The weighted reading is negative for signal 0 and positive for signal 1 whenever $E\le.00013$. To check this, use the upper corner in the weighted direction for signal 0 and the lower corner for signal 1. The sign survives because the worst errors can change the sum by at most $GE$.

## The exact error threshold for these boxes

The following weights give the largest possible guaranteed threshold in this error model,
$$
 w=\frac{(-127824685,107739587,45036975,-24951877)}{305553124},\qquad
 \delta=\frac{4047990554759}{30555312400000000}
 \simeq .00013248074514.
$$
Every $E<\delta$ gives strict separation by the sign of $w\cdot d$. For $E\ge\delta$ some allowed readings coincide, even if the decision rule is nonlinear.

**Proof.** Put $z=(-1,1,1,-1)$. Take $l=(4530,175380,947060,2605697)10^{-8}$ from box 0 and $r=(4533,259706,929165,2613029)10^{-8}$ from box 1. The four linear conditions
$$
 w\cdot\mathbf1=w\cdot k=0,\quad w\cdot z=1,\quad w\cdot(l+r)=0
$$
give the displayed $w$, with signs $z$. Thus $\max_{B_0}w\cdot v=w\cdot l=-\delta$ and $\min_{B_1}w\cdot v=w\cdot r=\delta$.

For the opposite direction choose $\lambda_*=43352829/76388281$ strictly between zero and one. The checker verifies the exact affine relation
$$
 \lambda_*r-(1-\lambda_*)l-\delta z=A_*\mathbf1+B_*k
$$
by rational elimination. Give label 1 gain $\lambda_*$ and input error $-\delta z$, and give label 0 gain $1-\lambda_*$ and input error $+\delta z$. The difference of these two amplified vectors is exactly the right-hand side. Adding that offset and drift to label 0 makes the records identical. No decision rule can separate identical records.

This last construction establishes sharpness for the **outer boxes**. It does not show that physical solutions realize the corners or that these are the best sampling times. The times were selected using the archived histories. Testing new incident histories and measuring or deriving a physical readout remain separate problems.
