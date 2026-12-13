# When does the scalar potential fall too quickly?

On a declining quadratic potential, increasing the mass parameter makes the field roll faster. The shell may still be contracting when the pressure available for recovery becomes insufficient. Here we show this happens on **continuous ranges of parameters**, conditional on the entry state and a bound on the wave force.

## 1. Entry conditions and result

Use the [gravity and energy equations](pressure.md) with nonnegative radiation fed at rate $\Gamma u^2$, entry after the last file sample and zero incident amplitude from the last sample onward, and the scalar equation from [the wave estimate](waves.md). Here $m$ denotes the scalar potential parameter, distinct from the Dirac mass. Let $.75\le\Gamma\le1$, $.08\le m\le.20$. Starting at entry into the quadratic portion of the potential, assume
$$
 .00123\le\phi\le.00125,\quad
 .014\le u\le.03,\quad
 -.01858\le H\le-.0134,\quad .94\le\alpha\le1 .
$$
For $\phi\ge.00123$, put $d=\sqrt{2p}-m(\phi-.001215)$, $V=d^2/2$, $p=.01272$. We require $|f|\le4\times10^{-9}$ on the contracting prefixes specified below, up to the applicable deadline. Section 3 verifies this for one active mode or two polar modes under explicit conditions.

| Range of $m$ | Rejection by elapsed proper time after entry |
|---|---:|
| .080 to .200 | 8.82 |
| .095 to .200 | 5.978 |
| .100 to .200 | 5.46 |
| .125 to .200 | 3.92 |

Rejection means that no turn has occurred and the state excludes a later regular first zero under the continuation conditions below. The final row also works by 5.612 under the weaker entry conditions $u\ge0$, $H\le-.013058$ with the other bounds unchanged. If the force estimate is available for only six units after entry, the first row still excludes a turn through those six units under the same conditions. These results are conditional on entering the stated box before any turn. They do not establish entry for every parameter choice.

### What must persist after rejection?

Keep the same gravitational equations, a regular history with $0\le V\le p$ from entry to a candidate first turn, and $\alpha\ge10^{-4}$ at that turn. No small wave force is needed after rejection. Let $C=4p+2p^2$, $A=.0452588$, $k=\sqrt{2C}$. Stop at the first occurrence of
$$
 \alpha\le.94,\qquad H\le-.01858,\qquad
 C\alpha^2-A+k\alpha^2 H\le0 .
$$
Any one excludes that turn. The radius test follows from the local inequality at zero rate. The acceleration estimate (1) in [pressure.md](pressure.md) uses only $|H|\le.03$ for the small shift, so it applies through $-.01858\le H\le0$ even before the final crossing in that note. If $H$ reaches $-.01858$, start the pressure test at its **last** such crossing before the proposed turn. Recovery is impossible because $.01858k>C-A$. Otherwise the test with $M=C$ applies directly from the third stopping condition. Changing the future potential range, or allowing a smaller candidate radius, would require a separate argument.

## 2. Comparison on the contracting interval

Work up to rejection, a possible first zero or the deadline. Set $q=u/d$ while $d>0$. Then
$$
 \dot q=m(1+q^2)-(\Gamma+b_s^2+3H)q-f/d,\qquad
 \dot d=-m q d.
$$
The scalar coupling satisfies $b_s^2<.0052$ for $\phi\ge.00123$. We have $0\le q\le.4$ throughout this interval. Indeed $.159<d(0)<.16$ and, while this box holds, $d(t)\ge.159(1-.20\cdot.4\cdot9)$ so $|f|/d<10^{-7}$. The right side for $q$ is positive at zero and negative at $.4$, including the most negative allowed $H$. Thus $\phi$ cannot decrease, $0<V\le p$ and $|V_\phi|<.032$ up to the deadline or stop.

Fix the lower parameter limit $m_0$ for a row and step $h=.002$. Let $q_i$ be a lower bound on $q$ at step $i$ and $v_i$ an upper bound on $V$. Start with the lower speed divided by $.16$ and $v_0=p$. From $\dot q\ge m_0-10^{-7}-Gq$ with $G=1.0052$, use
$$
 q_{i+1}=(1-Gh)\big(q_i+h(m_0-10^{-7})\big),\qquad
 l_i=\min(q_i,q_{i+1}),\qquad
 v_{i+1}=\frac{v_i}{1+2m_0 h l_i}.
$$
The linear comparison solution is monotone on each step and its endpoint exceeds the lower estimate by $e^{-Gh}\ge1-Gh$. Thus $q\ge l_i$ throughout. The update of $v_i$ follows from $\dot V=-2mqV$.

The kinetic coefficient $(1+e)/\mathcal D$ in [pressure.md](pressure.md) exceeds $.9995$ since $e\ge-2.2\times10^{-48}$ and the coefficient is increasing in $e$. With $u^2=2Vq^2$, convexity in $V$ on $[0,v_i]$ bounds $\Pi$ above by
$$
 B_i=\max(0,(4+2v_i-1.999\,l_i^2)v_i).
$$
Use the normalized squared radius $X=(\alpha/\alpha_{\rm entry})^2$, $N=XH$. With $X_i,N_i$ upper bounds at the start of a step, begin at $X_0=1$ and the upper entry value of $H$. Since $X$ decreases until a first turn, $\dot N<B_iX_i-A$ on this step by (1). Put $a_i=B_i X_i-A$ and advance
$$
 N_{i+1}=N_i+h a_i,\qquad X_{i+1}=X_i+2hN_i+h^2a_i.
$$
Both endpoints of the affine upper bound for $N$ are strictly negative on every step, excluding even a partial-step turn. The [checker](decay.py) rounds $q_i$ downward and $v_i,X_i,N_i$ upward to multiples of $10^{-16}$. At each listed deadline it obtains $CX_i-A+kN_i<0$. Since $\alpha_{\rm entry}\le1$ this implies the third rejection condition if neither other condition has already stopped the calculation.

## 3. Why the force bound can last nine proper units from contact

Use the archived inputs and either the single mode in [waves.md](waves.md) or the two polar modes in [pair.md](pair.md), with the corresponding nine-unit cutoff and preparation assumptions. Take $V=0$ at contact and $E_+(0)<5\times10^{-53}$. Assume entry by proper time .03 from contact and the state bounds of the wave estimate up to entry. Entry must follow the last sample since $.2(.00614)<.00123$. Before a stop, $\alpha\ge.94$ and $-.03\le H\le0$. On a provisional prefix with $E_+\le.02$, the trace has magnitude below $.00005$. Multiplying the energy equation by $\alpha^6$ and using $V\ge0$ gives
$$
 \alpha^6 E_+\le5\times10^{-53}+.01313+.00005/6<.94^6(.02).
$$
Here $6E_+-3u^2-4r_+=6V+2r_+\ge0$ with radiation included in $r_+$. Thus $E_+<.02$ and $|u|<.2$ persist. The scalar slope bound from Section 2 applies on the same provisional prefix, using $|f|\le4\times10^{-9}$.

Apply the nine-unit row of [waves.md](waves.md) or [pair.md](pair.md). The required $|V_\phi|\le.032$ after .03 now holds. The resulting $|f|<7\times10^{-10}$ closes the provisional estimate. The longest deadline plus entry time is below 9. The argument does not assume this bound on the force after rejection.
