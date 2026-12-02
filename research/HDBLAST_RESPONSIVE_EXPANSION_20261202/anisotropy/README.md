# Directional particle and field stresses at the endpoint

A gas can have almost equal pressures along three perpendicular axes while its particles still travel in narrow beams. Here we ask a gravitational question. How much of the *local quadratic matter term* in the scalar expansion and acceleration equations is lost when their inputs retain only density and mean pressure? The calculation uses the final sampled particle and Maxwell stresses from every evolution in this study. It assumes three identical species with equal weights and the cyclic orientations of the parent model. The three copies share the same numerical realization. [Three-field convention and directional-distribution tests](../../HDBLAST_AXIAL_CURRENT_20261121/triad/README.md)

The table uses the two 8,192-step responsive runs at the finest radial input resolution. In the recorded orientation the local directional-stress term has magnitude 0.000431% of the endpoint $H^2$ for the original launch and 0.0000133% for the changed launch. Across all 14 responsive endpoints, the upper bound over every common roll stays below $9.11\times10^{-6}H^2$. Changing the collision seed on the double-resolution original launch moves the zero-roll magnitude from $6.56\times10^{-7}$ to $3.12\times10^{-6}$ in units of $H^2$. The finer digits describe individual realizations. [All 38 endpoints, including controls](results.json)

| Responsive endpoint | Local shift to $H^2$ divided by $H^2$ | Upper bound on its magnitude over common rolls | Local acceleration shift divided by $H^2$ |
|---|---:|---:|---:|
| Original launch | $-4.31\times10^{-6}$ | $7.47\times10^{-6}$ | $1.33\times10^{-13}$ |
| Changed launch | $-1.33\times10^{-7}$ | $2.68\times10^{-7}$ | $2.25\times10^{-17}$ |

## From sampled momenta to the local gravitational source

Work in the orthonormal frame of observers fixed to the wall, with signature $(-,+,+,+)$. For final proper momenta $u$ in daughter-mass units and proper number-density weight $w$, the representative gas supplies $q_i=w\sum u_i$ and $P_{ij}=w\sum u_i u_j/\sqrt{1+|u|^2}$. Its Maxwell field adds $K E\times B$ to the flux and $K[(E^2+B^2)I/2-EE^T-BB^T]$ to the stress, with $K=2.54$ in code units. These weights already contain the collective normalizations. Average three cyclic permutations of the representative flux and stress. The neutral homogeneous sources contribute density and scalar pressure.

Let $e=T^{00}$, $q_i=T^{0i}$, $p=\mathrm{tr}(P)/3$, and $\pi=P-pI$ for the aggregate. The standard local tensor correction to the brane Einstein equation is

$$
 S_{ab}=\frac{T T_{ab}}{12}-\frac{T_{ac}T^c{}_b}{4}
       + g_{ab}\left(\frac{T_{cd}T^{cd}}8-\frac{T^2}{24}\right).
$$

Direct contraction gives $S_{00}=e^2/12-\pi_{ij}\pi_{ij}/8$ and $S_{00}+\sum_i S_{ii}=e^2/3+ep/2-|q|^2/2$. The energy flux cancels from the first expression, and the directional stress cancels from the second. In the parent units the scalar Hamiltonian contains $e^2$, and the scalar acceleration $\ddot a/a$ contains $-2e^2-3ep$. Matching these terms fixes the normalizations $12 S_{00}$ and $-6(S_{00}+\sum_iS_{ii})$. Relative to isotropic matter with the same $e$ and $p$, the projected **local** shifts are therefore

$$
 \delta_{\rm local} H^2=-\tfrac32\pi_{ij}\pi_{ij},\qquad
 \delta_{\rm local}(\ddot a/a)=3|q|^2 .
$$

These equations use the established effective brane stress tensor. This calculation evaluates its two projections on the simulated endpoints. [Maartens, Eq. 7](https://arxiv.org/abs/hep-th/0004166) · [Maartens and Koyama, review](https://arxiv.org/abs/1004.3962)

## Orientation checks and interpretation

The cyclic average makes all three diagonal entries equal and all three distinct off-diagonal entries equal to $c=(P_{xy}+P_{yz}+P_{zx})/3$ from the representative gas plus field. The shifts simplify to $-9c^2$ and $(q_x+q_y+q_z)^2$ using the representative flux in the latter expression. The JSON reports the two shifts divided by endpoint $H^2$, along with gas and Maxwell contributions to $c$. These ratios describe terms in equations evaluated on the scalar trajectory.

For a common angle $\alpha$ rotating each species and its field about its own primary axis, $3c(\alpha)$ contains a second harmonic with coefficients $P_{xy}$ and $(P_{xx}-P_{yy})/2$ and a first harmonic with coefficients $P_{xz}+P_{yz}$ and $P_{xz}-P_{yz}$. Adding the two harmonic amplitudes bounds $|3c|$ for every such roll. The squared flux combination has exact maximum $(|q_z|+\sqrt2\sqrt{q_x^2+q_y^2})^2$. These orientation bounds hold for the measured representative moments and cyclic construction. Independent species histories or a changed pulse would require new particle and field data.

The code checks the projected formulas against the full four-dimensional tensor on 40 boosted kinetic ensembles. It checks the angular bounds with 64 explicit rotations per ensemble. Finite sampling affects the small residual off-diagonal components. An endpoint test cannot bound a time integral or a sampling error, determine the gravitational shear or projected bulk Weyl tensor, or establish a thermal distribution. A full anisotropic evolution would have to solve for the wall's shear and the gravitational field in the bulk. For example, shear contributes positively to the normal-frame Hamiltonian constraint, and its magnitude is unknown here.

```sh
python -B anisotropy/check.py --input live/results.json --output anisotropy/results.json
```
