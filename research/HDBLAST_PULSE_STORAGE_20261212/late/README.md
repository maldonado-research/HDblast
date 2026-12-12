# The late scalar and the duration of radiation expansion

Both oscillator preparations reach the late numerical cut at receiver time 5,000 after the pulse ends. At that point a comparison of the remaining scalar energy, ordinary radiation and curvature bounds **at least another 67.67 e-folds of radiation-dominated expansion** in this model. This means a radius increase by a factor greater than $2.45\times10^{29}$ while the material radiation share stays above 99.9967% and the squared expansion rate stays within 1% of the term linear in the radiation density. The estimate begins well after the accelerated stage. It presumes that the same equations and absence of external flux persist.

The same bounds imply eventual recollapse. In the center case the maximum radius lies between $3.5301\times10^{64}$ and $3.5302\times10^{64}$ in the adopted units. In the offset case the interval is $3.5315\times10^{64}$ to $3.5317\times10^{64}$. These estimates use the simulated initial conditions and the specified scalar potential. They do not determine a temperature. [Computed bounds](results.json) · [Reproduction code](check.py)

## Energy transfer after climbing the ramp

On a common exterior cut after the external flux ends and the coupling gate closes, the scalar potential has become exactly quadratic about the displaced minimum $\phi_f$. Set $x=m(\phi-\phi_f)$, $u=\dot\phi$ and $S=(x^2+u^2)/2$. Let $B$ be the remaining pressureless buffer and $r$ the ordinary radiation density. All overdots refer to the receiving clock. With $e=S+B+r$,

$$
\dot x=mu,\quad \dot u=-mx-(\gamma+3H)u,\quad
\dot B=-(\lambda+3H)B,\quad
\dot r=\gamma u^2+\lambda B-4Hr.
$$

In particular $\dot e=-H(3u^2+3B+4r)$ and $C=ra^4$ is nondecreasing. The instantaneous conversion rate from scalar energy to radiation is $\gamma u^2/S$ when $S>0$. The friction coefficient $\gamma$ is a model input.

At constant $D=\gamma+3H>2m$, a scalar on the slower decaying mode has $u=-z x/m$, where $z=2m^2/(D+\sqrt{D^2-4m^2})$. Its energy decays at rate $2z$, of which $2\gamma z/D$ comes from conversion to radiation. This gives an estimate when $H$ varies slowly. The bounds below allow $H$ to vary throughout the expansion and include both modes.

## A uniform energy bound

Start at an expanding numerical cut marked by $*$, with $S_*$ strictly below the potential at the gate edge. The late dust density is too small to represent in the primary calculation. We use $\log B_* = \log B_{25}+3\log(a_{25}/a_*)-\lambda(t_*-25)$ and verify that both logarithms are below $-2700$. The comparison retains a conservative upper bound $B_*\le10^{-300}$. The field stays on the quadratic side while expanding because $\dot S=-D u^2\le0$. The tuned Friedmann equation $H^2=e(2+e)+\mu/a^4-a^{-2}$ and the energy balance give

$$
0\le H\le h=\sqrt{e_*(2+e_*)+\mu/a_*^4},\qquad D\in[\gamma,\gamma+3h].
$$

For $0<c<1$ the quantity $W=S+c xu$ satisfies $(1-c)S\le W\le(1+c)S$. The sign of $-2(\dot W+k W)$ is given by the quadratic form with matrix

$$
\begin{pmatrix}
2cm-k & c(D-k)\\
c(D-k) & 2D-2cm-k
\end{pmatrix}.
$$

The matrix depends linearly on $D$, so it suffices to check positive semidefiniteness at both endpoints. Its determinant is $(1-c^2)(D-k)^2-(D-2cm)^2$. The code takes $c=\min(\gamma/(2m),2m/(\gamma+3h),0.8)$, chooses $k$ just below the smaller endpoint value of $D-|D-2cm|/\sqrt{1-c^2}$ and checks both matrices directly. This proves $S\le A\exp[-k(t-t_*)]$ with $A=W_* /(1-c)$, including phases at which the instantaneous conversion rate vanishes.

## How long does the radiation approximation last?

If $k>4h$ and $\lambda>h$, then $S a^4\le A a_*^4$ and $B a^4\le B_*a_*^4$. Define $\alpha=(A+B_*)/r_*$. The material radiation fraction stays above or equal to $1/(1+\alpha)$. In

$$
\frac{H^2}{2r}=1+\frac{S+B}{r}+\frac{e^2}{2r}
+\frac{\mu}{2C}-\frac{a^2}{2C}
$$

the three positive corrections total at most $\alpha+e_*(1+\alpha)/2+\mu/(2C_*)$. The program checks that this is below 0.01. The absolute curvature contribution stays below or equal to 0.01 until $a/a_*=\sqrt{0.02 C_*}/a_*$. Consequently $0.99\le H^2/(2r)\le1.01$ throughout this interval. The lower speed bound $\dot a\ge\sqrt{1.98 C_*}/a$ ensures that the receiver reaches the stated radius in finite model time.

## A later maximum

Using $\dot{(ea^4)}=Ha^4(4S-3u^2+B)$ and the decay estimates gives

$$
ea^4\le K=a_*^4\left(e_*+\frac{4h A}{k-4h}+\frac{h B_*}{\lambda-h}\right).
$$

The Friedmann equation implies that the first maximum lies between $L=\sqrt{2C_*+\mu}$ and $U=\sqrt{2K+\mu+K^2/L^4}$. Indeed $\dot a^2\ge L^2/a^2-1$ prevents an earlier maximum. At any accessible $a\ge L$, the constraint implies $a^2\le 2K+\mu+K^2/a^4\le U^2$. The acceleration equation gives

$$
\frac{\ddot a}a=e(2+e)-\frac{\mu}{a^4}-(1+e)(3u^2+3B+4r)
\le-2(1-\alpha)r .
$$

Here $e\le(1+\alpha)r$ and $\alpha<1$. Hence $\ddot a\le-2(1-\alpha) C_*/U^3<0$ up to the maximum, which occurs in finite time. This continuation assumes the same matter equations, no new influx and positive closed spatial curvature. The inequalities use the numerically prepared state as input. Numerical errors in that earlier preparation are assessed through separate integrations.
