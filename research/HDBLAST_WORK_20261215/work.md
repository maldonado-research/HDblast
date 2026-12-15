# What an intermediate count adds to the work balance

[Study guide](README.md) · [One-parent calculation](ledger.md) · [Birth ensemble](ramps.md)

A pair count made while the interaction is on exposes a time endpoint. In this perturbative model that endpoint generates a logarithm in the count. In an expanding background, two work terms inherit the same logarithm. It cancels from the final energy excess if the pulse has sufficient regularity. Changing which modes are counted and changing which modes actually interact can have quite different effects.

## The intermediate endpoint

Use the pair spectrum of [cost.md](../HDBLAST_SOFT_20261215/cost.md) for one parent of comoving momentum $P>0$ and conformal age $L>0$. The variable $\sigma=k+y-P\ge0$ is the pair's total comoving energy above $P$, where $k,y$ are the two massless daughter momentum magnitudes. A cutoff on $\sigma$ differs from a cutoff on scalar momentum $k$. Take smooth $\Omega(t)>P$, $d=\Omega-P$, $\phi'=d$ and $b_\pm=\sqrt{1\pm P/\Omega}$. Primes in this note denote conformal time derivatives unless indicated otherwise. Choose one real pulse $h\in H^1_0(0,L)$ with both endpoints zero. An intermediate readout uses its history through $t$. Refitting a pulse to finish at each $t$ would change the evolution.

For all counts, energies and work below, take the **order-$\eta$ term divided by $\eta$**, expanding at fixed regulator first. Amplitudes have the corresponding $\sqrt{\eta}$ removed. For channels $j=\pm$, put $\delta_+=0$, $\delta_-=2P$, $c_j^2=(\sigma+\delta_j)/(4\pi)$ and define

$$
 f_j=h b_j e^{i\phi},\qquad F_j(t,\sigma)=\int_0^t f_j(s)e^{-i\sigma s}ds,\qquad
 n=\sum_j c_j^2|F_j|^2,\qquad N_\Lambda(t)=\int_0^\Lambda n(t,\sigma)d\sigma .
$$

Since $f_j(0)=0$, integration by parts gives

$$
 F_j=\frac{i}{\sigma}\left[f_j(t)e^{-i\sigma t}-D_j\right],
 \qquad D_j=\int_0^t f'_j(s)e^{-i\sigma s}ds .
$$

Set $\alpha=\sum_j |f_j|^2/(4\pi)=h^2/(2\pi)$. The remainder after subtracting $\alpha/\sigma$ from $n$ at high frequency is absolutely integrable, uniformly in $t$. In fact Parseval bounds $\int_0^\infty |D_j|^2d\sigma$ by $2\pi\|f'_j\|_2^2$. On $[R,\infty)$ the integral of $|D_j|/\sigma$ is at most $\sqrt{2\pi/R}\|f'_j\|_2$ by Cauchy–Schwarz, and that of $|D_j|^2/\sigma$ at most $2\pi\|f'_j\|_2^2/R$. The $\delta_j$ terms have another inverse power. For any fixed reference frequency $\lambda>0$,

$$
 N_\Lambda(t)=\alpha(t)\log(\Lambda/\lambda)+p_\lambda(t)+O(\Lambda^{-1/2}),\qquad
 p_\lambda=\int_0^\lambda n\,d\sigma+\int_\lambda^\infty (n-\alpha/\sigma)d\sigma .
$$

This is one exposed endpoint, half the unit box coefficient at $h=1$. At $t=L$, $\alpha=0$ and Parseval also gives a finite first moment since $\sigma F_j=-iD_j$. A divergent intermediate coefficient cannot be interpreted as an exact probability at arbitrarily large cutoff.

## Energy and signs at fixed cutoff

Write $A_j=-ic_j\overline{F_j}$ for interaction-picture amplitudes. Define interaction energy density $u$ and explicit work rate density $w$ by

$$
 u=2\operatorname{Re}\sum_j A_j^* c_j h b_j e^{i\sigma t-i\phi},\qquad
 w=2\operatorname{Re}\sum_j A_j^* c_j (h b_j)' e^{i\sigma t-i\phi}.
$$

The phase derivative belongs to free evolution. Since $A_j'=-ic_j h b_j e^{i\sigma t-i\phi}$, the term from differentiating $A_j^*$ in $u$ has zero real part. The phase term gives $-(\sigma-d)n'$. Consequently

$$
 \mathcal E=(\sigma-d)n+u,\qquad u'=w-(\sigma-d)n',\qquad
 \mathcal E'=w-\Omega'n .
$$

The free energy here measures the change relative to keeping the parent, including the order-$\eta$ loss of parent probability. Both endpoint interaction energies vanish. Integrating yields

$$
 \Delta_\Lambda=E_{\rm pair,\Lambda}-\Omega(L)N_\Lambda(L)
 =\int_0^\Lambda(\sigma-d(L))n(L,\sigma)d\sigma=W_\Lambda-B_\Lambda ,
$$

$$
 W_\Lambda=\int_0^L dt\int_0^\Lambda w\,d\sigma,\qquad
 B_\Lambda=\int_0^L\Omega' N_\Lambda\,dt .
$$

For $C=\int_0^L\Omega'\alpha\,dt$ and $B_*=\int_0^L\Omega' p_\lambda\,dt$,

$$
 B_\Lambda=C\log(\Lambda/\lambda)+B_*+o(1),\qquad
 W_\Lambda=C\log(\Lambda/\lambda)+B_*+\Delta_\infty+o(1).
$$

Both slopes are positive for $\Omega'>0$ and a nontrivial pulse. The expansion term enters the difference with a **minus** sign. For static $\Omega$ both slopes vanish. Doubling $\lambda$ adds $C\log 2$ to each finite part and leaves $\Delta_\infty$ unchanged. An interpretation as heat or energy drawn from a source needs a physical prescription for state preparation, detection and stress energy.

On a bounded age interval, take a bounded birth density and uniform bounds on $P$, $\Omega$, $b_j$ and their time derivatives along each trajectory. With a smooth pulse $h_L(t)=R(L)w_0(t/L)$ vanishing at both ends and bounded $R$, the small-$L$ derivative norm squared can grow as $1/L$. The extra integral over $0\le t\le L$ makes the drift bound integrable over ages. A final energy needs its own uniform bound. In [window.md](../HDBLAST_SOFT_20261215/window.md) pulses compressed without attenuation into arbitrarily short lifetimes give a separate logarithm in the final energy, which adds to the explicit work slope. [Fixed-duration ramps](ramps.md) instead allow the rise and fall to overlap. Removing the frequency cutoff at fixed pulse and shortening the pulse are distinct limits.

## Three ways to move a cutoff

Let $K(t)=\Lambda\rho(t)$ with smooth $\rho>0$ bounded away from zero on the interval. Choosing a cutoff at the final time and holding it fixed throughout is already covered above.

### 1. Read out a moving band of an unchanged evolution

Integration of $\mathcal E'$ up to the instantaneous boundary gives the flux term

$$
 \Delta_{K(L)}=W_{<K}-B_{<K}+\int_0^L K'(t)\mathcal E(t,K(t))dt .
$$

Writing $Z_j=e^{i\sigma t}D_j$ yields the exact identity

$$
 \mathcal E=\frac{1}{4\pi}\sum_j(1+\delta_j/\sigma)
 \left[-|f_j|^2+|Z_j|^2-\frac{d}{\sigma}|f_j-Z_j|^2\right].
$$

The Riemann–Lebesgue lemma holds uniformly on the compact family of truncations of $f'_j$ in $L^1$, hence $Z_j\to0$ uniformly in $t$. The free and interaction terms approach $+\alpha$ and $-2\alpha$ respectively. When $f'_j\in W^{1,1}$, another integration by parts gives $Z_j=O(1/\sigma)$ and $\mathcal E=-\alpha[1+d(1+P/\Omega)/\sigma]+O(\sigma^{-2})$. The flux is then

$$
 -\Lambda\int_0^L\rho'\alpha\,dt
 -\int_0^L\alpha d(1+P/\Omega)\frac{\rho'}{\rho}\,dt+O(\Lambda^{-1}) .
$$

The restricted work has the opposite linear term. The drift keeps its slope $C$ with finite shift $\int_0^L\Omega'\alpha\log\rho\,dt$.

### 2. Multiply the interaction by a smooth moving taper

Use $H_j=h b_j S(y)$ with $y=\sigma/K(t)$, where real $S$ is $C^4$, equals one below 1 and vanishes above 2. Integrate over a fixed space of modes and include the full derivative $H_j'$ in $w$. Assume a $C^1$ pulse smooth on finitely many closed pieces with $h=h'=0$ at both ends. The modified transform $F_j$ uses $H_j e^{i\phi}$. Time derivatives of the taper are uniformly bounded in the transition band $\sigma\asymp\Lambda$. Repeated integration by parts gives

$$
 F_j e^{i\sigma t-i\phi}=\frac{iH_j}{\sigma}+\frac{H_j'+idH_j}{\sigma^2}+O(\sigma^{-3}),
 \qquad n=\frac{\alpha S^2}{\sigma}+\frac{\alpha d(2+P/\Omega)S^2}{\sigma^2}+O(\sigma^{-3}).
$$

The final $F_j$ is $O(\sigma^{-3})$, so the final excess differs from the sharp fixed result by $O(\Lambda^{-3})$. Integrating the leading density against $\Omega'$ gives the limiting shift of **both** work terms relative to that result,

$$
 \delta B_\infty=\int_0^L\Omega'\alpha\left[\log\rho+\int_1^2 S(y)^2\frac{dy}{y}\right]dt .
$$

The part of the explicit work coming from $h b_j\partial_t S$ alone has a different asymptotic form. Insert the transform above in $w$ and use $\sum_j(h b_j)^2=2h^2$ and $\sum_j(h b_j)^2(d+\delta_j)=2h^2d(1+P/\Omega)$. Integrating $S\partial_t S$ against $d\sigma$ gives $\Lambda\rho'\int_0^2 S^2dy/2$, and against $d\sigma/\sigma$ gives $\rho'/(2\rho)$. Thus

$$
 W_{\rm motion}=-\Lambda\int_0^L\alpha\rho'\,dt\int_0^2 S^2dy
 -\int_0^L\alpha d(1+P/\Omega)\frac{\rho'}{\rho}\,dt+O(\Lambda^{-1}).
$$

For a fixed physical threshold on $\sigma/a$, $\rho=a$ and $\Omega^2=P^2+\mu^2a^2$. Then $d(1+P/\Omega)\rho'/\rho=\Omega'$. The constant equals **$-C$** for every such taper, matching the subleading flux in case 1. The linear term depends on the taper and cancels in the total work. Omitting $\partial_t S$ would leave an uncancelled linear term.

### 3. Switch the interaction with a moving hard step

For strictly increasing $\rho$, each swept mode starts abruptly at $s=K^{-1}(\sigma)$. Its final transform integrates $f_j$ only from $s$ through $L$. The exposed endpoint gives $n(L,\sigma)=\alpha(s)/\sigma+O(\sigma^{-2})$ for smooth data. Substituting $\sigma=K(s)$ gives additional count $\int_0^L\alpha\rho'/\rho\,dt+o(1)$ and additional pair energy $\Lambda\int_0^L\alpha\rho'\,dt+O(1)$. For monotone decrease retaining decoupled states, replace $\rho'$ by $|\rho'|$. This changes the final spectrum. Assigning work to a jump requires a convention for instantaneous switching or a specified order of smoothing and cutoff limits.

These are statements about an imposed interaction at leading order. The calculations in [ledger.md](ledger.md) test fixed sharp limits and smooth tapers, with an independent time-domain projection following [moments.md](../HDBLAST_SOFT_20261215/moments.md). No physical divergence or measurement of plasma energy follows from this regulator comparison.
