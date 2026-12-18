# The vacuum quadrupole has a nonzero displacement

Consider the [two-vacuum equations](vacuum.md) at angular degree two, with $L=8$, interior mass zero and exterior mass 8. For **every $9/5\le e\le2$ and every real $s>0$**, the regular interior and fixed-boundary exterior columns with positive endpoint normalizations satisfy
$$
 \psi_->0,\qquad \phi_-<0,\qquad
 \psi_+>0,\qquad \phi_+>0
$$
at the shell. Consequently the first two rows of the junction matrix have the strictly negative minor
$$
 \det\begin{pmatrix}\phi_+&-\phi_-\\ \psi_+&-\psi_-\end{pmatrix}
 =\phi_-\psi_+-\phi_+\psi_- <0.
$$

At any positive root of the full determinant a zero displacement would force both bulk amplitudes to vanish. The common displacement $\xi$ is therefore nonzero, independently of the pressure slope in the last row. In the fixed scalar gauge the mixed spatial curvature shear on either face is
$-\xi e^{-2}(\nabla^i_\Omega\nabla_j^\Omega Y)^{\rm TF}$, where $e$ denotes the shell radius. The degree-two trace-free Hessian is nonzero. The isotropic background gives no shear under a first-order change of material frame. This argument tests the character of a root. Its existence still requires the full junction calculation.

## Relating the two radial systems

Write $X_v=r\sqrt f\,V$ for the variable called $X$ in [vacuum.md](vacuum.md). Write $Z$ for the different variable called $X$ in [independent.py](independent.py). A dot denotes $d/d\log r$. On either side set
$$
 j=\mu/r^2,\quad f=1+r^2-j,\quad g=2j-1,\quad C_0=L+3g,
 \quad H=(r^2+j)/f,\quad P=s^2 f(e)/L,\quad R=Pr^2/f,
$$
$$
 \beta=1+3R,\qquad \gamma=\frac{4\mu}{(1+3P)r^4+\mu}.
$$
The two sides use their respective values of $P$. The algebraic constraint for $\phi$ gives the invertible triangular change
$$
 Z=\frac{\phi+(2+3R)\psi}{3(H+3R)}
   =\frac{X_v+f\gamma\psi}{C_0}.
$$
Indeed $f(H+3R)\gamma=4j$. Substituting $X_v=C_0 Z-f\gamma\psi$ in the first row of the vacuum system gives
$$
 \dot\psi=(L/f-3\beta)Z+(\beta-\gamma)\psi .
$$
For the other row use $\dot f=2Hf$, $\dot\gamma=\gamma(\gamma-4)$ and $\dot C_0=-12j$. Differentiating $C_0 Z=X_v+f\gamma\psi$ gives
$$
 C_0\dot Z=\dot X_v+f\gamma[(2H+\gamma-4)\psi+\dot\psi]+12j Z .
$$
After inserting the second vacuum row and the preceding expression for $\dot\psi$, the coefficient of $\psi$ is
$L(1+R)-4+(3R-1)g+8j=C_0(1+R)$.
The coefficient of $Z$ reduces using $H-1=g/f$ to $C_0[-3(1+R)+\gamma]$. Thus
$$
 \dot Z=-(2+\beta-\gamma)Z+(1+R)\psi .
$$
These are the two equations used by the independent solver. Under the same change the regular center has $Z/\psi\to1/5$ and the exterior decaying branch has $Z/\psi\to(1+P)/(1+3P)$.

## Interior signs

Set $W=\psi-3Z$ and $F=1+R$. Then
$$
 \dot Z=\gamma Z+F W,\qquad
 \dot W=(L/f-6\gamma)Z-(2+\gamma)W.
$$
In the core $\gamma=0$. Both $Z$ and $W$ start positive near the center and stay positive, since $\dot Z=F W$ and $d(r^2W)/d\log r=r^2 LZ/f$. Hence $\psi>3Z>0$. The constraint now gives
$$
 \phi=3(H+3R)Z-(2+3R)\psi<(H-2)\psi<0
$$
because $H=r^2/(1+r^2)$ there.

## Exterior signs

Work inward with $\lambda=-\log(r/e)$ and use a subscript $\lambda$ for differentiation. Put
$$
 y=r^2,\quad D=y^2+y-8,\quad M=(1+3P)y^2+8,\quad N=D+Py^2,
 \quad J=H-1=\frac{16-y}{D}.
$$
Then $f=D/y$, $F=N/D$, $\gamma=32/M$, $y_\lambda=-2y$ and $F_\lambda=2J(F-1)$. While $Z>0$ define $u=3-\psi/Z$. The system becomes
$$
 Z_\lambda=(-\gamma+Fu)Z,\qquad
 u_\lambda=G(u)=\frac{8y}{D}-6\gamma+(2+2\gamma)u-Fu^2 .
$$

Use the two comparison functions
$$
 l(y)=\frac{19}{10}-\frac2y,\qquad
 U(y)=\frac{17}{8}+\frac{14}{5y}.
$$
At infinity $Fu\to2>19/10$ and $u\to2/(1+P)<17/8$. The two strict inequalities below hold throughout $y\ge81/25$ and $P\ge0$.
$$
 \begin{aligned}
 A&= F G(l/F)+2J(F-1)l/F+4/y>0,\\
 B&= 28/(5y)-G(U)>0 .
 \end{aligned}
$$
At a proposed lower contact $Fu=l$, the derivative of $Fu-l$ is $A$. At an upper contact $u=U$, the derivative of $U-u$ is $B$. Both derivatives point strictly into the permitted region. Hence
$$
 0<l/F<u<U<3.
$$
The last inequality follows at the smallest radius already. Since $Z_\lambda/Z$ is bounded on each finite interval, the solution cannot encounter $Z=0$ there. Thus $\psi=(3-u)Z>0$ through the shell. Finally
$$
 \frac{\phi}{Z}=3(H-2)+(2+3R)u>0\qquad(r=e)
$$
because $H(e)=(e^4+8)/(e^4+e^2-8)\ge2$ for $9/5\le e\le2$.

## Exact sign check

Run `python3 -I -B sign.py` in this directory. The [checker](sign.py) requires only the Python standard library. To reproduce the inequalities multiply $A$ by $y^2D^2MN$ and $B$ by $y^2DM$. The multipliers are strictly positive. Substituting $F=N/D$ cancels $F^2(l/F)^2$ to $l^2$. Direct degree counting then bounds the two polynomial degrees in $(y,P)$ by $(10,3)$ and $(6,2)$ respectively.

Set $y=81/25+w$. The checker reconstructs the ordinary power coefficients in $(w,P)$ by applying exact forward differences in each variable. For degree at most $d$, the values at $0,1,\ldots,d$ determine the polynomial as the sum of its order-$i$ forward differences at zero times $\binom{x}{i}$. The code expands those binomial polynomials into powers. The resulting lower comparison has 43 positive coefficients and one zero. The upper comparison has 21 positive coefficients. Both constant terms are strictly positive, proving the inequalities on the entire nonnegative quadrant.
