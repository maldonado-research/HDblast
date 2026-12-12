# What would make the internal wave exert a sideways stress?

The [previous material comparison](../HDBLAST_DONOR_PRESSURE_20261212/) gives an internal wave energy per solid angle $E_Y$ and an isotropic pressure $pE_Y/(3R^3)$ with $p=0$ or $1$. Neither case has a preferred direction. Giving the outward radial flux an angular modulation would leave its angular stress zero. Even a scalar angular pressure perturbation proportional to the unit metric has zero projection onto a transverse traceless (TT) harmonic. A second-order mechanism would be a separate problem.

Here is one way to **specify** the missing linear material response. It explains the time profile chosen for the new test. It leaves the strength and pattern undetermined.

## A dependence on directional stretch

Give each comoving patch of the donor a reference metric $\gamma$ and a prescribed trace-free, divergence-free material tensor $\mathbb T$ on its unit three-sphere of labels. Use the induced spatial metric $q$ in these labels. Define local volume radius $\mathcal R$, shape strain $B$ and channel scale $A$ by

$$
\mathcal R=(\det(\gamma^{-1} q))^{1/6},\quad
B=\tfrac12\log(\mathcal R^{-2}\gamma^{-1}q),\quad
A=(\mathcal R/R_0)^p\exp[\epsilon\,{\rm tr}(\mathbb T B)] .
$$

Here $\mathbb T$ is mixed using $\gamma$ and the logarithm acts on the positive spatial matrix. For $q=R^2\gamma$ we get $\mathcal R=R$, $B=0$. Hold the labels, reference tensor and internal canonical fields fixed in the spatial variation. With lapse $N$ and internal coordinate $\xi$ take the same wave action per reference solid angle,

$$
S_Y=\tfrac12\int d\lambda\,d\xi\left[\frac{A}{N}Y_\lambda^2-
\frac{N}{A}Y_\xi^2\right],\qquad
E_Y=\int\frac{P_Y^2+Y_\xi^2}{2A}\,d\xi,\qquad
P_Y=A Y_\lambda/N .
$$

The interaction at the endpoint is assumed independent of $q$ in these variables. Varying the wave action at fixed velocities, or the negative of the Hamiltonian at fixed momentum, gives $N E_Y\,\delta\log A$ per coordinate time. At the spherical state

$$
\delta\log A=\frac p6{\rm tr}(q^{-1}\delta q)
+\frac{\epsilon}{2}{\rm tr}(\mathbb T q^{-1}\delta q).
$$

Equate this variation to $NR^3 S^{ij}\delta q_{ij}/2$. The wave contributes

$$
S^i{}_j=\frac{E_Y}{R^3}
\left(\frac p3\delta^i{}_j+\epsilon\mathbb T^i{}_j\right).
$$

The second term supplies precisely the tested mixed stress. If the response metric is $q=R^2(\gamma+2H_T\mathbb T)$ with $H_T=O(\epsilon)$, the volume has no linear correction and the exponent is already $O(\epsilon^2)$. The internal clock, energy, radial surface motion and trace pressure can therefore use their unperturbed histories to first order. The divergence of the added stress is zero at this order, and contracting it with the isotropic expansion gives zero. Its product with the induced shear would enter the work budget at second order.

This is a constitutive example in material coordinates. It assumes a pattern is prepared coherently on each donor, aligned across the two sides. It supplies no dynamical mechanism to prepare the material labels or explain such alignment. We have not shown that a complete relativistic medium with these degrees of freedom has stable, causal perturbations, or that the two radial streams arise from that medium. For background on the distinction between material and detector variables see [Belgacem, Maggiore and Moreau, arXiv:2403.16550](https://arxiv.org/abs/2403.16550). The particular exponential dependence here is a modeling choice.

## A stress check and a limit to inference

Using the [pointwise bound](literature.md) $g_\ell$ for the harmonic, each principal pressure of the channel is bounded in magnitude by $(p/3+|\epsilon|g_\ell) E_Y/R^3$ on this background. For either $p$, all five individual orders and $|\epsilon|=0.001$ the prefactor is below 0.456. This is a sufficient local pressure check, with no implication that 0.001 is the physical coupling. Multiple harmonics require a joint bound. The code returns **derivatives at zero coupling**, so the displayed unit response does not assume $\epsilon=1$.

The receiver measures the linear action of a propagation operator on a stress history. Its clock, radius and scattering potential also depend on the chosen background. A different history can mimic part of a change in propagation. The fixed-stress replay is a deliberately imposed boundary condition to test this ambiguity. Its stress does not follow the free-end material law. Explaining the source and fixing the available range of profiles are necessary before attempting an inverse inference.
