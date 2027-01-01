# Can a reciprocal wall catch a known pulse?

[Fixed receiver](reciprocity.md) · [Mechanical guide](guide.md) · [Clock tests](timing.csv) · [Code](schedule.py)

**Yes, if the coefficients can follow a program tailored to the incident pulse and the intended wall motion.** The force, bulk return and heat then agree at each instant with the ideal absorbing trajectory. The program is reciprocal with its controls held fixed. Swapping source and receiver over an entire history is a different operation.

## Least instantaneous drag

Take one prepared bulk mode, a silent bath and the separate background loss $\Gamma v^2$. At one time require incident amplitude $l_0$, velocity $v_0$, zero bulk output and coupling force $F_0$. Write $c$ for the instantaneous drive coefficient, $\beta$ for direct signed reflection and $g$ for the drag **excluding** $\Gamma$. The [reciprocity calculation](reciprocity.md) gives

$$
 c l_0=F_0+g v_0,\qquad 2\beta l_0=c v_0,\qquad c^2\le 2g(1+\beta).
$$

Multiply the inequality by $l_0^2$ and use both equalities. This gives

$$
 F_0^2\le g(2l_0^2-F_0 v_0).
$$

For the ideal drive let $s=\sqrt\gamma$, $q=l_0-sv_0$, $A^2=l_0^2+q^2$ and $F_0=s(l_0+q)$. The parenthesis is exactly $A^2$ because $F_0 v_0=l_0^2-q^2$. Wherever $A>0$,

$$
 g\ \ge\ g_{\min}=\frac{\gamma(l_0+q)^2}{l_0^2+q^2}\ \le\ 2\gamma .
$$

The upper bound applies to the **minimum**. The limiting minimum at the start of the sine ramp is $2\gamma=20$ since $v_0/l_0\to0$. A slow turn-on alone does not cure the mismatch at fixed drag 10. After shutoff $g_{\min}=\gamma$ whenever the field moves.

## Attaining equality

Program a unit vector $n=(a,p)^T=(l_0,q)^T/A$ and a signed ratio $k=s(a+p)$. For actual inputs $z=(l,h)^T$ from bulk and bath and velocity $v$, set

$$
 U=2n^Tz-kv,\qquad Y=nU-z,\qquad F=kU.
$$

Then $\|Y\|^2+Fv=\|z\|^2$ for arbitrary inputs. The direct scattering matrix $2nn^T-I$ is symmetric, the velocity coefficient is $-kn$, and the drive vector is $2kn$. Thus the frozen reciprocal identity holds and $g=k^2=g_{\min}$. At the target $h=0$, $l=l_0$, $v=v_0$, one gets $U=A$, $Y=(0,q)^T$ and $F=F_0$. The construction remains regular at $q=-l_0$, where $k=0$.

At simultaneous zeros there is no imposed minimum. Use $n=(1,1)^T/\sqrt2$ at launch. After the last ray keep the direction vertical through all field turns. The law is invariant under $n\to -n$. Before shutoff, the tabulation requires the nominal history including the field response. Recomputing the direction instantly from the actual inputs would introduce feedback. The resulting composite map need not be reciprocal.

## A small reflected power can hide a large force error

With $h=0$, let $q_*=l-sv$ and $d=a q_*-p l$. Direct expansion gives

$$
 Y_B=(a+p)d,\qquad Y_D-q_*=-(a-p)d,\qquad
 F-s(l+q_*)=2sp d .
$$

The mismatch $d$ is the signed component of $(l,q_*)$ perpendicular to the programmed direction. Power returned to the bulk is quadratic in it. Force error can occur at first order.

For a controlled bench test, prescribe the instantaneous [stationary-source history](response.md) at $\eta=1$ and delay only the programmed direction by $\Delta$. Use the launch direction before time zero. Integrate from launch through $t_{\rm off}+\Delta$, with measure $R^3dt$ proportional to area times wall time. Report $\int Y_B^2/\int l^2$ and the relative force norm $\sqrt{\int(F-F_0)^2/\int F_0^2}$ over that same window.

| Clock lag | Returned energy | Relative force error |
|---:|---:|---:|
| 0 | 0 | 0 |
| 0.001 | 0.000627% | 0.310% |
| 0.01 | 0.0622% | 3.04% |
| 0.05 | 1.42% | 12.95% |
| 0.1 | 4.70% | 20.95% |

[Replay](schedule.py) checks 20,000 signed inputs and compares Gauss–Legendre orders 256 and 512, splitting at all original and delayed joins. The weighted integrals compare local powers and do not include transport to a distant observer. This prescribed-motion test isolates sensitivity. A self-consistent perturbed trajectory would have a different velocity and a returning bulk wave. The parameter $\Delta$ differs from the spring relaxation time $\tau$.

The algebraic program omits the energy and dynamics of its controller. The [guide action](guide.md) shows both a failure of a one-coordinate implementation and a stationary extension that accounts explicitly for a clock.
