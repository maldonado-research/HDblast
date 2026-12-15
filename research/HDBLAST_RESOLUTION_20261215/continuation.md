# Extending the finite-bin argument below the upper strip

[Upper-strip proof](bins_limit.md) · [Exact pair kernel](inverse.md) · [Timing states](../HDBLAST_TIMING_20261215/README.md)

**Only the sharp cut at the parent energy needs a separate test.** For the finite scattering model of the timing study, adding any finite list of distinct cuts $0<c<1.005$, $c\ne1$, cannot put the odd transfer function in the span of the lower moments unless it was already in that span. We prove this statement by continuing the exact amplitudes in incident energy. No physical negative kinetic energies are used as input states.

## 1. The relation to test

Keep $D=1+y$, $x=(y-0.42)/0.415$, $y\in[a,b]=[0.005,0.835]$, and $s=\sigma/d$. Write $n,t,T_c$ for the count, signed transfer and count with $s>c$ in the units of [the upper-strip proof](bins_limit.md), now viewed as functions of $y$. The odd part is $F_o(y)=[F(y)-F(y^*)]/2$, with $y^*=0.84-y$.

Suppose a linear combination of $x,n_o,t_o$ and finitely many $(T_c)_o$ vanishes identically on the band. Counts for $c\le0$ coincide with $n$, and for $c\ge1+b$ they vanish. All coefficients of distinct cuts in $[1+a,1+b)$ vanish by the one-sided singularities in the upper-strip argument. The remaining cuts stay strictly below the endpoint throughout the physical band, hence are smooth there. We show that all their coefficients except possibly that of $c=1$ vanish too.

## 2. Why continuation of the exact wave is possible

Use the spatial coordinate $z=dQ\in[0,q]$, $q=8$, the Hann profile $h(z)=\sin^2(\pi z/q)$, $m=0.84$, $\eta=10^{-8}$ and $v=\sqrt{0.9996}$. The dimensionless cutoff in $s$ is four. Write

$$
 p_i=\sqrt{2my},\qquad p_o=\sqrt{2mD},\qquad p_c=\sqrt{2m(4-D)} .
$$

Start on the positive branches. The outgoing parent kernel at separation $l=|z-z'|$ is $R_i(l)=-im\exp(ip_i l)/p_i$. Integrating the outgoing continuum kernels with the spectral weights gives

$$
 R(l)=\frac{\eta}{2\pi}\left[
 -i\int_0^{p_o}\left(D+v-\frac{p^2}{2m}\right)e^{ipl}\,dp
 -\int_0^{p_c}\left(D+v+\frac{p^2}{2m}\right)e^{-pl}\,dp
 \right].
$$

Indeed, substituting $p=\sqrt{2m|D-s|}$ cancels the inverse speed in the open and closed Green functions. The displayed integrands are entire in $p$. Their primitives depend holomorphically on the upper limits, uniformly for $0\le l\le q$ on compact parameter sets.

Let $\mathcal R_i,\mathcal R$ denote the integral operators with these kernels on the spatial interval and use $h$ also for multiplication by the profile. Eliminating the continuum gives

$$
 \psi_y=(I-B_y)^{-1} e^{ip_i z},\qquad B_y=\mathcal R_i h\mathcal R h .
$$

Away from $y=-1,0,3$ the chosen roots are locally holomorphic. On the connected continuation surface starting from the physical band, $B_y$ is a holomorphic family of compact integral operators on $C[0,q]$. Invertibility at a physical point follows from the [earlier uniform Neumann bound](../HDBLAST_TIMING_20261215/README.md). By analytic Fredholm theory the inverse continues meromorphically along the surface.

For clarity, locally approximate $B$ at the patch center by a fixed finite-rank $UV$, possible by uniform separated approximation of its continuous kernel. Shrink the patch so $E=B-UV$ has norm below one. Then $I-E$ has a holomorphic inverse and the remaining inversion reduces to the finite matrix $I-V(I-E)^{-1}U$. Its determinant is holomorphic and nonzero somewhere on a patch containing an invertible point. A chain of overlapping patches propagates this property, with only isolated poles of the inverse. This also explains why an intermediate resonance need not invalidate the continuation.

Define $\psi_y^\sharp$ by the same construction with $i$ replaced by $-i$ in the physical formulas, keeping the same root branches. It equals $\overline{\psi_y}$ on the physical band and is separately meromorphic. Complex conjugation of the running complex parameter would not give a holomorphic continuation.

## 3. Isolating a single new branch point

In the kernel of [the inversion calculation](inverse.md), put $\xi=s-1$. Replace the sum of squared overlap magnitudes by

$$
 2\int_0^q\int_0^q h(z)h(z')\psi_y(z)\psi_y^\sharp(z')
 \cos\!\left(\sqrt{2m(y-\xi)}(z-z')\right)\,dz\,dz' .
$$

This agrees on physical energies after summing both directions. The cosine is entire in $y-\xi$ by its even series. The remaining kernel prefactor $(1+\xi+v)\sqrt{m/2}/(2\pi u_y)$, with $u_y=p_i/m$, adds no new branch location. Thus $K(\xi,y)$ is entire in $\xi$ and meromorphic in $y$ on the indicated surface. Poles come from factors independent of $\xi$.

For $0\le c<1+a$ the physical integral continues as

$$
 T_c(y)=\sqrt{D-c}\,L_c(y),\qquad
 L_c(y)=\int_0^1 K\!\left(y-(D-c)u,y\right)\frac{du}{\sqrt u}.
$$

The integrable weight and locally uniform expansions make $L_c$ meromorphic on the same surface. It is nonzero as a germ, since $T_c$ is strictly positive on the physical band by the positive diagonal and continuity. Isolated zeros or poles do not alter that fact. The case $c=0$ gives $n$. For $t$ use $c=0$ and include $D(1-u)-1$ in the integrand. Their only possible branch locations in the finite plane are $-1,0,3$.

Fix one cut $0<c<1+a$, $c\ne1$. Its new branch point $y_c=c-1$ belongs to $(-1,a)$ and differs from zero. At that point $y^*=0.84-y_c$ lies strictly in $(b,1.84)$. Thus the reflected wave has no root branch there, and neither does any reflected lower cut. All other unreflected lower cuts have distinct branch points. Continue the proposed identity along a common path from the open physical interval to a punctured neighborhood of $y_c$, avoiding the finite root set, its reflections and isolated poles. Such a path can first avoid all root points, then detour around the discrete poles on its compact lift. A small loop about $y_c$ leaves every term unchanged except the unreflected factor $\sqrt{y-y_c}$ of $T_c$. In particular, local meromorphic poles are single-valued. Subtracting the continued identity from the original local one forces the coefficient of $(T_c)_o$ to vanish. This argument works even if the path to $y_c$ must pass around $y=0$.

## 4. The parent-energy threshold

The only remaining span test for arbitrary finite sharp cuts is

$$
 t_o\ \notin\ \operatorname{span}\{x,n_o,(T_1)_o\}.
$$

The root of $T_1$ coincides with the incident speed threshold, so the preceding loop cannot isolate it. A nonzero determinant of the moments of $n,T_1,t$ against three odd test polynomials orthogonal to $x$ suffices. The [interval determinant proof](basis.md) places this determinant strictly below zero for the same Hamiltonian. Consequently the [odd polynomial construction](bins_limit.md) gives reflected positive incident densities that match every selected sharp bin exactly and transfer energy with opposite signs. Without a cut at one, the earlier timing certificate already supplies the needed independence of $t_o$ from $x,n_o$.

The result concerns finite lists of ideal sharp edges and one fixed interaction kernel. Smooth detector responses, continuously chosen thresholds and other Hamiltonians may have different analytic structure.
