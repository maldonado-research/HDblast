# Can a passive guide encode a particular pulse?

[Matching schedule](schedule.md) · [Line conventions](junction.md) · [Checks](guide.py)

**A fixed curve can encode the launch, but it runs backwards when the field retraces its motion after shutoff.** A second version adds an inertial clock. Its energy is constant along the chosen path and enters the power balance for perturbed inputs. Both are autonomous boundary models on a stationary patch.

Take the incident wave and field velocity as port data. The functions $l_0(t),v_0(t)$ specify one pair to be matched. The force at that pair is the test here. Evolving a free field on a stationary patch would also require its own equation of motion. Using data from an expanding wall does not recover its dynamics from this action.

## A curve joining two line ends

Use two lossless half-lines with fields $u=(u_B,u_D)^T$ for the bulk and bath. At their common end impose a holonomic constraint $u(t,0)=Q(X)$, meaning the two endpoint values must lie on a curve. Use arc length $X$, tangent $n=Q'(X)$, $s=\sqrt\gamma$ and $\mathbf 1=(1,1)^T$. For $v=\dot\phi$ take

$$
 S=\frac12\int dt\int_0^\infty dz\,
 (|\dot u|^2-|\partial_z u|^2)
 +\int dt\left[\tfrac12v^2-U(\phi)-s\mathbf 1^T Q(X)v\right].
$$

Write $a=(l,h)^T$ for incoming waves, $Y$ for outgoing ones, $e=a+Y=\dot u(t,0)$ and $j=a-Y=\partial_z u(t,0)$. Variation in $X$ gives $n^T(j-s\mathbf 1v)=0$. Variation in $\phi$ gives the applied force $F=s\mathbf 1^T e$. Defining $k=s\mathbf 1^T n$, we find

$$
 e=n\dot X,\qquad \dot X=2n^T a-kv,\qquad
 Y=(2nn^T-I)a-knv,\qquad F=k\dot X .
$$

The junction stores no energy. At the same $X$ any two trials satisfy $e_1^Tj_2-F_1 v_2=0$, giving both losslessness and the reciprocal work identity. The state $X$ can nevertheless differ between histories.

## Shape and range of the match

On the target with $h=0$, put

$$
 q=l_0-sv_0,\qquad A=\sqrt{l_0^2+q^2},\qquad
 X_0(t)=\int_0^t A(w)\,dw,\qquad
 Q(X_0(t))=\int_0^t (l_0(w),q(w))^T\,dw .
$$

Where $A>0$ the tangent is $n=(l_0,q)^T/A$. Substitution gives $\dot X=(2l_0^2-s(l_0+q)v_0)/A=A$. Thus $X=X_0$ solves the boundary equation and yields $Y=(0,q)^T$ and $F=s(l_0+q)$. This is a design for one known trajectory.

Two qualifications matter for the [slower source](https://github.com/maldonado-research/HDblast/blob/23c7ddc689e03138950bdf55bbd9e502b4a18e25/research/HDBLAST_PULSE_SOURCE_20270101/source/events.csv).

* At launch $l_0=\lambda t+O(t^2)$ with $\lambda>0$ and $v_0=s\lambda t^2+O(t^3)$. Hence $X_0\sim\lambda t^2/\sqrt2$ and the tangent angle is $\pi/4-s^2 t/2+O(t^2)$. The tangent has a continuous limit but the curvature diverges as $X^{-1/2}$. For these fixed signals every solution from zero has the same leading behavior, since $\dot X/t\to\sqrt2\lambda$ by continuity. Between any two such paths the derivative of the right side in $X$ is $O(t/\sqrt X)=O(1)$ near launch. The usual differential inequality for their difference gives local uniqueness. A bounded-curvature approximation would need a new error analysis.
* At the last ray $v_0>0$. Continue with $n=(0,-1)^T$. For $a=0$ the equation becomes $\dot X=sv$, so $X-X_{\rm off}=s(\phi-\phi_{\rm off})$. The tabulated field rises from $0.14067$ at shutoff to $0.14357$ at the turn, then falls to $0.02461$ by exit. It must pass back through the join. Immediately below it the earlier curve has $n_B\ne0$ and $k\ne0$, giving $Y_B=-kn_Bv$ during motion. Extending the vertical ray further in the forward direction cannot prevent this return.

## A regular launch with a dynamical clock

One extra coordinate separates different visits to the same field value. Add $M\dot T^2/2$ to the boundary Lagrangian, $M>0$. Replace $Q(X)$ everywhere by a family of straight guides

$$
 Q(X,T)=Q_0(T)+n(T)X,\qquad Q_0'(T)=n(T)B(T),\qquad |n|=1 .
$$

Here $X$ measures displacement along a straight guide from its design point. The functions are built into the action and have no explicit wall-time dependence. Tabulate the design at clock reading $T=T_i+t$. During the pulse take $B=A$ and the earlier $n$. After shutoff take $n=(0,-1)^T$ and the **signed** $B=sv_0$. This keeps $Q_0'=(l_0,q)^T$ through every subsequent turn. The tangent now has finite derivative with respect to $T$ at launch. The given pulse permits piecewise smooth coefficients, with a possible jump of $n'$ at shutoff.

Write $w=j-s\mathbf 1v$. The $X$ equation still gives $n^T w=0$. Since $n^T n'=0$, the remaining equations are

$$
\begin{aligned}
 \dot X &= 2n^T a-kv-B\dot T,\\
 e &= n(2n^T a-kv)+X n'\dot T,\qquad Y=e-a,\\
 F &= s\mathbf 1^T e,\qquad
 M\ddot T=Q_T^T w=X(n')^T w .
\end{aligned}
$$

With $X=0$, $T=T_i+t$, $h=0$ and the target signals, the right sides give $\dot X=\ddot T=0$. This proves exact tracking including onset, turn and retrace. The equations require no division by the instantaneous drive. Clock drift and guide displacement can matter under perturbations. In fact

$$
 |a|^2-|Y|^2-Fv=e^T w
 =\dot T M\ddot T=\frac{d}{dt}\frac{M\dot T^2}{2}.
$$

The prepared clock carries energy $M/2$ per area even when it does no work. Off the design path it may supply or absorb energy. The reduced field and wave ports alone therefore have no general passivity guarantee for this version.

## Time reversal and scope

The stationary action admits a time-reversal convention with $\phi$ even and the line fields and $X$ odd. For the first guide extend $Q$ oddly through the launch. For the clock version take $T$ odd as well, $n,B$ even in $T$ and $Q_0$ odd. This can be arranged by choosing $T_i>0$, setting $B=0$ below launch on $[0,T_i)$, extending the tangent angle smoothly to a constant near zero and reflecting. The coupling is then invariant since both $Q$ and $v$ change sign. The reverse experiment exchanges incoming and outgoing waves and reverses the prepared guide coordinates. It generally needs an incoming bath signal.

The examples trade a universal response for a known trajectory and internal state. They do not establish robust tracking, a physical clock with negligible stress, or a generally covariant realization of the guide. The effects of area weighting in the [line model](junction.md) apply here too.

Run `python3 -IB guide.py` to check the target, the clock power identity away from the target and the reversal rule using rational test data.
