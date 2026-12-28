# Propagating vacuum fluctuations through a moving shell

[Exact checks](response.py) · [Wall and gravitational equations](../HDBLAST_SURFACE_FIELD_20261228/action.md) · [Finite quantum sector](../HDBLAST_SURFACE_FIELD_20261228/feedback.md)

## A gradient identity

Consider a single real field on the common receiving wall. Keep complete scalar harmonic levels $1\le n\le M$, with $n^2$ independent real oscillators at each level. Work in the round sector and project the quantum sources onto the integrated energy, the spatially averaged isotropic pressure and the corresponding force on the retained surface trace. Use the product incoming conformal vacuum and deterministic initial geometry. The response below includes the reaction of the mean quantum state to a changed history.

Let $O$ and $B$ be real outputs of a differentiable coupled evolution. Vary the initial mode ratio $z_n=b_n/a_n$ from zero by setting
$$
 z_n(0)=(x_n+i y_n)/n
$$
for every real standing wave at level $n$. Write $g_O$ for the gradient of the full output with respect to these $2M$ real coordinates at zero. Include the change of the readout event, for example the first crossing of a specified radius.

**Claim.** The covariance induced by the symmetrized vacuum source kernel through the linearized retarded equations is
$$
 \mathcal C_{OB}=\tfrac12 g_O\cdot g_B.
$$
If taking derivatives with respect to unscaled real and imaginary parts of $z_n$, use a weight $1/(2n^2)$ per component instead. The identity concerns the specified linear response. It gives no estimate of the nonlinear remainder.

## The two source quadratures

Fix the mean history for the moment. In conformal time $d\eta=d\tau/R$ the normalized complex mode $f_n$ satisfies
$$
 f_n''+(n^2+V)f_n=0,\quad V=R^2 F,\quad
 f_n(0)=(2n)^{-1/2},\quad f_n'(0)=-in f_n(0).
$$
Here $V(0)=0$. For one oscillator write $q=f_n c+\bar f_n c^\dagger$, with $c$ the incoming annihilation operator. The coefficients multiplying $c^2$ in the subtracted energy and subtracted square are
$$
 h_n=\tfrac12[(f_n')^2+(n^2+V)f_n^2],\qquad d_n=f_n^2 .
$$
These squares are complex. The identity subtractions affect the mean evolution and its susceptibility, but drop out of the centered fixed-history operators. The coefficients of the density, pressure and trace acceleration from one oscillator at fixed history are respectively
$$
 \frac{\xi h_n}{R^4},\qquad
 \frac{\xi(h_n-Vd_n)}{3R^4},\qquad
 -\frac{\xi d_n}{4 Z R^2}\partial_\Phi F .
$$
The weight $\xi$ already counts the common wall once. Spatial integration and orthonormality diagonalize the retained quadratic sources in a real harmonic basis. This projection omits anisotropic stresses and local fluctuations.

For any two such sums with coefficients $u_n(\eta)$ and $v_n(\eta')$, the symmetrized connected kernel is
$$
 \tfrac12\langle\delta U(\eta)\delta V_{\rm obs}(\eta')+
                  \delta V_{\rm obs}(\eta')\delta U(\eta)\rangle
 = 2\sum_n n^2\,{\rm Re}\,[\bar u_n(\eta)v_n(\eta')] .
$$
Indeed, the centered quadratic acting on the vacuum contributes only its two-creation term, and $\langle c^2(c^\dagger)^2\rangle=2$. All times and all source channels at a given level must share the same two quadratures. Independent draws at successive times would destroy the correlations. The same applies to independent draws for the force and pressure. For instance $h_n'=V'd_n/2$ relates them in the energy balance.

On the fixed history the normalized solution launched with ratio $z$ is $(f_n+z\bar f_n)/\sqrt{1-|z|^2}$. The change in a quadratic expectation per oscillator is $2\,{\rm Re}(\bar z u_n)$ at first order. Multiplying by $n^2$ copies gives the two derivatives
$$
 \partial_{x_n}\langle U\rangle=2n\,{\rm Re}\,u_n,\qquad
 \partial_{y_n}\langle U\rangle=2n\,{\rm Im}\,u_n .
$$
A check on the second sign is the free solution $d_n=e^{-2in\eta}/(2n)$. The derivative of the whole square sum with respect to $y_n$ is $-\sin(2n\eta)$. Half the dot product of these derivative rows gives the kernel above, including its unequal-time and cross-channel terms. The shared perturbation of each multiplet is a way of computing derivatives. The factor $1/n$ accounts for the independent vacuum copies.

## Why a coupled derivative propagates the kernel

Write $X$ for the classical shell, trace, clock and bulk history. Eliminate the oscillators by solving them along a specified $X$. Denote their means by $S[X,w]$, with $w=(x_1,y_1,\ldots,x_M,y_M)$. The differentiable classical equations including the constraints can be written schematically as $\mathcal F(X,S)=0$. Linearizing gives
$$
 (\mathcal F_X+\mathcal F_S S_X)\delta X
       = -\mathcal F_S S_w\,\delta w .
$$
The columns of $S_w$ at fixed $X$ are exactly the source derivatives just derived. $S_X$ includes changes in the mode functions, proper and conformal clocks, surface coupling, stress factors and energy subtraction. It is causal and in general nonlocal in time. Keeping the mode equations as part of the evolving state computes the same derivative by the chain rule.

Suppose the constrained system has a unique regular retarded linear response on the interval considered. Apply that same real linear response to an additive centered quantum source on the mean background. For an output that uses the source directly, include that direct term as well. Calling the resulting linear map $L_O$, one has $g_O=L_O S_w$. Propagating the symmetrized kernel $S_w S_w^{\mathsf T}/2$ with $L_O,L_B$ gives the claim. The intrinsic source enters once. Adding separate noise to the differentiated solutions would count it twice. At finite time step, a derivative of the discrete algorithm approximates this construction and needs its own resolution tests.

This argument is conditional on the linear approximation, the homogeneous projection and the chosen finite Hamiltonian. It assumes no independent incoming metric or bulk fluctuations. In particular it does not derive a probability distribution for quantized gravity, a local noise kernel or a covariantly renormalized continuum limit.

## Equal radius and the gravitational constraint

Use any monotone evolution label $u$ shared within a family of simulations. If $R(u_*)=R_*$ and $R_u(u_*)\ne0$, differentiation of the event gives
$$
 g_{O|R_*}=g_{O|u_*}-\frac{O_u}{R_u}\,g_{R|u_*}.
$$
This correction removes a perturbation that merely shifts the clock. At a turning point the formula can fail. When interpolating the trajectory, both the radius and the output must participate in the derivative.

Let $\rho,p$ include both matter components without tension, $\sigma=9/8+\rho$, $k=\dot R/R$ and $m$ be the adjacent gap mass. Overdots here use receiving proper time. The junction constraint and balances give
$$
 k^2=\sigma^2-1-R^{-2}+m/R^4,\qquad
 \dot\rho=2J-3k(\rho+p),\qquad
 \dot m=-4R^4(\sigma J+kP),
$$
$$
 \dot k=R^{-2}-2m/R^4-3\sigma(\rho+p)-2P .
$$
The derivative of $k^2-\sigma^2+1+R^{-2}-m/R^4$ vanishes on these equations. On a common radius with $k>0$,
$$
 2k\,g_k=2\sigma\,g_\rho+g_m/R_*^4 .
$$
Thus the variance of $k$ depends on the covariance of the matter and gap responses. Even the sign of that cross term matters. Using only the instantaneous explicit stress dependence of $\dot k$ misses the responding flux $J$, normal pressure $P$, moving boundaries and changed bulk field.

## Controls and scope

* At launch the excess conformal energy is $\sum_n n(x_n^2+y_n^2)/[1-(x_n^2+y_n^2)/n^2]$. Its gradient vanishes. At finite deformation include this energy in the initial gravitational constraint and work budgets. Sampling order-one deformations as physical initial conditions would inject energy, and could even violate $|z_n|<1$.
* In a final free interval on a **fixed** history, $N_n$ is the mean occupation of one oscillator. The normalization $|a_n|^2-|b_n|^2=1$ gives $h_n=n a_n b_n$ there. Hence $\|g_E\|^2/2=2\sum_n n^4 N_n(1+N_n)$ for the fixed-history energy. This is a useful check before allowing the geometry and trace to respond.
* With $K$ independent identical species each assigned weight $\xi/K$ at fixed total weight, the mean history and its susceptibility are unchanged. The induced covariance for common classical outputs scales as $1/K$. This conditional scaling excludes additional fluctuations and any change in the mean model.
* The [standard-library test](response.py) compares rational squeeze derivatives against independent vacuum contractions under two symplectic maps, checks the free energy variance and tests the junction variation before and after shifting the crossing. It exercises algebra and normalization. Testing the time evolution is a separate numerical question.
