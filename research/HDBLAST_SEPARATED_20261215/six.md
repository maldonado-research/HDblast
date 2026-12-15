# Six spatial modes stay open as the gap changes

[Model](README.md) · [Arithmetic checks](count.py) · [Large-gap proof](distance.md)

Use $M=20$, $\delta=1/8$, $L=9.7$ and the spatial operator $D_d=T-\delta N-U_d$ of the two separated regions. Its essential spectrum begins at $-1/4$. We count with multiplicity, without assuming distinct eigenvalues. There are **exactly six** spatial levels in the open chain window for each $E\in[4.999,5.001]$ and every finite $d\ge0$. An open mode need not have a large transition amplitude.

The bottom bound $D_d\ge-5/4$ puts the lower cutoff $E-81/8$ below the whole spectrum. The upper cutoff $E-49/8$ ranges from $-1.126$ to $-1.124$. Inside each slab the occupation matrix has the two eigenvalues

$$
d_{\pm,j}=\frac{-1\pm\sqrt{257}}{16}-\frac{j}{8}
$$

for each value $j=0,1$ of the inactive donor bit. The first three Dirichlet sines on each interval, extended by zero and multiplied by the internal vector at $d_{-,1}$, span a six-dimensional trial space. Its maximum energy is at most $d_{-,1}+9\pi^2/(ML^2)<-1.126$.

## A uniform upper count

Count negative directions of $M(D_d-b)$ at $b=-1.124$. Lower the exterior and gap potentials to $-1/4$ times the identity. Reflection through the midpoint of the gap combined with swapping the bits gives sectors $\eta=\pm1$. In either sector work on the left half-line up to this midpoint. The left exterior at fixed trace costs at least $4\|y(0)\|^2$, since its decay constant is $\sqrt{20(-1/4-b)}>4$. For the gap, let $S$ swap the bits and $P_\pm=(I\pm\eta S)/2$. The midpoint conditions are Neumann on $P_+$ and Dirichlet on $P_-$. Minimizing the gap form at fixed right trace $v=y(L)$ gives at least

$$
4\tanh(2d)\|P_+v\|^2+4\coth(2d)\|P_-v\|^2 .
$$

Here replacing the gap decay constant by 4 lowers the form. At contact impose $P_-v=0$.

First impose $v=0$ on the slab and keep the left boundary penalty 4. Only the mode at $d_{-,1}$ permits oscillations. Its wave number is $q=\sqrt{20(b-d_{-,1})}$. The solution with left derivative four times its value is proportional to $\sin(qx+\arctan(q/4))$. Since $3\pi<qL+\arctan(q/4)<4\pi$, exactly three eigenvalues of this scalar problem are below $b$. This follows by increasing $q$ from zero and counting the Dirichlet zeros at $L$. No mode is at the trial energy.

Next lift the zero-trace restriction. Every field in the slab is a sum of a zero-trace field at $L$ and the solution at $b$ with the prescribed right trace and left Robin condition. Integration by parts makes the two form-orthogonal. The solution adds a quadratic form on $v$ given by its right logarithmic derivative in each internal eigenmode. The oscillating derivative is

$$
q\cot(qL+\arctan(q/4))>-1/2.
$$

Indeed $1.144<q<1.145$ and $0<qL-7\pi/2<0.112$. Apply the tangent addition formula. For each of the other modes put $a=\sqrt{20(d_{\pm,j}-b)}$. Its derivative is at least $a\tanh(aL)$ by dropping the left penalty. This exceeds 1 for $d_{-,0}$ and 6 for the two upper levels.

Write $\Pi_j$ for the lower interior eigenprojector with inactive bit $j$. Thus the slab trace matrix is bounded below by

$$
H=6I-5\Pi_0-\tfrac{13}{2}\Pi_1.
$$

For $d\ge1/8$ the gap penalty exceeds $1/2$ on both subspaces. For $0<d\le1/8$, the $P_-$ penalty is at least $2/d\ge16$. In both sectors $H+16P_-$ is positive definite, which also suffices on the allowed contact traces. In the active bit basis the nonzero block of $\Pi_j$ is

$$
\frac12\begin{pmatrix}
1-1/\sqrt{257}&16/\sqrt{257}\\
16/\sqrt{257}&1+1/\sqrt{257}
\end{pmatrix}.
$$

[The program](count.py) checks all leading principal minors at both ends of a rational enclosure for $1/\sqrt{257}$. Convexity gives positivity in between. Hence lifting the trace restriction adds no nonpositive direction. The comparison form has just three negative directions per sector and no null eigenstate. The variational bounds then give six levels below $-1.126$ and no additional level at or below $-1.124$. This controls channel availability, independently of the numerical quadrature for how strongly each channel is fed.
