# EDSTAT2027 static deformation

One executable reads one configuration and computes displacement, strain, stress and tilt in an isotropic, horizontally layered elastic half-space. The layered solver combines the EDGRN propagator and EDCMP source summation of [Wang, Lorenzo-Martín and Roth (2003)](https://doi.org/10.1016/S0098-3004%2802%2900111-5). It supports a general **symmetric** moment tensor, including volume change, and independent body forces.

## Choose the calculation

| Header | Use |
| --- | --- |
| `EDSTAT2027 RUN FULL` | Build six unit-response tables and sum any mixture of MT, FORCE and BOTH points. |
| `EDSTAT2027 RUN SHEAR` | Build three potency tables and sum point, line and rectangular shear dislocations. |
| `EDSTAT2027 RUN OKADA` | Calculate dislocations in a homogeneous half-space with the analytical solution. No tables are needed. |

For FULL and SHEAR, replace RUN by BUILD to end after the velocity model. With SYNTH, retain the directory line, omit the grid and model, and continue at the receiver layout. Use the same directory and basis as the preceding build. One run has one receiver depth. Use a separate working directory for each library and for concurrent runs. All paths are relative to the working directory. Create directories before running. Named output files are replaced.

Save the input below as `edstat2027.inp` and run `edstat2027 edstat2027.inp` or supply the input filename on standard input. In a FULL calculation the order is as follows.

1. Give the header and a quoted table directory ending in a slash. For RUN or BUILD specify receiver depth, the radial grid and the source-depth grid, each grid as count, minimum and maximum. Then specify the wavenumber sampling parameter and the model row count. Each model row contains index, depth, P speed, S speed and density in SI. Repeat a depth to represent a discontinuity. The last material extends to infinity.
2. For RUN or SYNTH, layout 0 takes the receiver count then north/east pairs in parentheses. Layout 1 takes a count and two endpoints. Layout 2 takes two rows giving count, minimum and maximum, first north and then east. Supply the output directory, four binary switches and four names in displacement, strain, stress, tilt order.
3. Give `POINTS n` and one row per point. `MT` takes N, E, D in metres then NN, NE, ND, EE, ED, DD in N m. `FORCE` takes the same position followed by north, east and down forces in N. `BOTH` takes the position once, then the six moments followed by the three forces. A positive down component acts into the Earth.

FULL uses `edgrn.mss`, `edgrn.mds`, `edgrn.mcl`, `edgrn.iso`, `edgrn.fz` and `edgrn.fx`. SHEAR uses `edgrn.ss`, `edgrn.ds` and `edgrn.cl`. Cover every source cell and receiver pair. In SHEAR, out-of-range contributions can be skipped with a warning and a coincident axial node can be replaced by the first nonzero radial sample. Avoid interpreting that sample as a point-source limit. FULL rejects interpolation through a singular node.

SHEAR replaces the POINTS block by a count and rows containing index, slip, north, east, depth of the upper corner, length, width, strike, dip and rake. Use metres and degrees. Integrated slip is in square metres for a line and cubic metres for a point. For OKADA replace the table directory, grids and model by one row giving receiver depth and the two Lamé constants in Pa. Retain the same receiver, output and dislocation blocks. The analytical route handles dislocations only. Use a constant elastic model in FULL for moments and forces in a uniform half-space.

```{literalinclude} ../../fortran_src_codes/edstat2027_src/edstat2027.inp
:language: text
```

## Python workflow

Run this example from an installation that includes the EDSTAT2027 executable. To build only, omit both sources and receivers. To reuse the text tables with Fortran, omit the model and all grid parameters. To read the memory-mapped binary library, call `seek_edstat2027`. It accepts the same sources and receivers without launching Fortran.

The Python FULL build retains the six tables `edgrn.mss`, `edgrn.mds`, `edgrn.mcl`, `edgrn.iso`, `edgrn.fz`, `edgrn.fx` for standalone reuse. It also stores one float32 NumPy array per table, indexed by source depth, radius and field, with a shared `edstat2027.json` header. The reader accumulates in double precision and returns float32. The older five-mechanism arrays use [the EDGRN/EDCMP reader](edgrn_edcmp.md). They cannot supply the missing volume and force responses.

For the layer propagator and shear dislocation integral, see [EDGRN](edgrn-derivation.md) and [EDCMP](edcmp-derivation.md). The following derivation includes general moment and force jumps.

```{literalinclude} ../../examples/edstat2027.py
:language: python
```

## Grid and model limits

Use 2–10001 radial nodes for FULL or 2–10000 for SHEAR and 2–402 source depths. The model accepts 2–1000 rows, starting at the surface. Specify depth in m, velocities in m/s and density in kg/m³. Fortran approximates a layer with nonpositive S speed by an elastic solid with $V_s=0.01V_p$. The Python builder expects positive velocities. Use at most 500000 receivers and 1000 dislocation rectangles. SHEAR permits up to 1000000 quadrature points.

The standalone program uses north, east and down. The [finite-fault function](finite-fault.md) `synthesize_finite_fault` accepts a FULL binary library, positions in km and NED input moments. It returns ENU vectors and symmetric tensors in EE, EN, EU, NN, NU, UU order. The direct Python function `seek_edstat2027` retains the native units and axes.

## From static equilibrium to six kernels

Let $x,y,z$ point north, east and down. Use $L=\lambda+2\mu$, $K=\lambda+\mu$, $\delta=\delta_h\delta_s$ with a horizontal point delta and a delta at source depth. For a point force $P$ and symmetric moment $M$, equilibrium and the constitutive relation give

$$
\begin{aligned}
\varepsilon_{ij}&=(\partial_i u_j+\partial_j u_i)/2,\\
\sigma_{ij}&=\lambda\varepsilon_{kk}\delta_{ij}+2\mu\varepsilon_{ij},\\
\partial_j\sigma_{ij}+P_i\delta-M_{ij}\partial_j\delta&=0,\\
\mu\nabla^2\mathbf u+K\nabla(\nabla\cdot\mathbf u)
&= M\nabla\delta-P\delta .
\end{aligned}
$$

The last line applies within a constant layer. Take upper minus lower for every jump. A vertical derivative of a discontinuous displacement contributes $-[u_i]\delta_s$. The singular stress is $S_{ij}\delta_s$, where $S_{zz}=-L[u_z]$, $S_{az}=-\mu[u_a]$, $S_{ab}=-\lambda[u_z]\delta_{ab}$ for horizontal indices $a,b$. Matching the coefficients of $\delta_s'$ and $\delta_s$ gives

$$
\begin{aligned}
S_{iz}&=M_{iz}\delta_h,\\
-[t_i]+\partial_a S_{ia}&=M_{ia}\partial_a\delta_h-P_i\delta_h,\\
[u_z]&=-M_{zz}\delta_h/L_s,\qquad [u_a]=-M_{az}\delta_h/\mu_s,\\
[t_z]&=P_z\delta_h,\qquad
[t_a]=P_a\delta_h+
(\lambda_s M_{zz}\delta_{ab}/L_s-M_{ab})\partial_b\delta_h .
\end{aligned}
$$

Here $t_i=\sigma_{iz}$ denotes regular traction and $s$ selects the source material. Thus a force creates a traction jump. A moment also has derivatives of a delta and can create a displacement jump. The force cannot be recovered by rescaling a shear dislocation.

### Layer propagation and source matching

For azimuthal order $m$, use $\Phi=J_m(kr)A(\theta)$ and $\Psi=J_m(kr)B(\theta)$. Write $A'=-\chi mB$, $B'=\chi mA$. Project displacement onto $\mathbf e_z\Phi$, $\nabla_h\Phi/k$ and $\nabla_h\Psi\times\mathbf e_z/k$, with coefficients $U,V,W$. Denote the corresponding tractions by $E,F,G$. Since $\nabla_h^2\Phi=-k^2\Phi$, the divergence amplitude is $U'-kV$. Then

$$
\begin{aligned}
 E&=LU'-\lambda kV,\quad F=\mu(V'+kU),\quad G=\mu W',\\
 E'&=kF,\quad F'=2\mu k^2V-\lambda k(U'-kV),\quad G'=\mu k^2W,\\
\frac{d}{dz}\begin{pmatrix}U\\ E\\ V\\ F\end{pmatrix}
 &=\begin{pmatrix}0&1/L&\lambda k/L&0\\0&0&0&k\\
 -k&0&0&1/\mu\\0&-\lambda k/L&4\mu K k^2/L&0
 \end{pmatrix}\begin{pmatrix}U\\ E\\ V\\ F\end{pmatrix},\\
\frac{d}{dz}\begin{pmatrix}W\\G\end{pmatrix}
 &=\begin{pmatrix}0&1/\mu\\ \mu k^2&0\end{pmatrix}
 \begin{pmatrix}W\\G\end{pmatrix}.
\end{aligned}
$$

Primes on the state variables are depth derivatives. For either matrix $H$, propagation through signed thickness $h$ is $\exp(hH)$. Continue displacement and traction across welded interfaces. Propagate a zero-traction basis from the surface and the decaying solutions from the lower half-space to the source plane. If their columns are $Y_u,Y_l$, the source jump $b$ fixes the coefficients by

$$
\begin{pmatrix}Y_u&-Y_l\end{pmatrix}
\begin{pmatrix}a_u\\a_l\end{pmatrix}=b,\qquad
y(z_r)=Y_{u,l}(z_r)a_{u,l}.
$$

Use the upper or lower solution on the receiver side. Project the jumps using $\langle\delta_h,g\rangle=g(0)$ and $\langle\partial_a\delta_h,g\rangle=-\partial_a g(0)$. The angular norm is $2\pi$ for order zero and $\pi$ otherwise. At the origin $J_0(x)=1-x^2/4+\cdots$, $J_1(x)=x/2+\cdots$, $J_2(x)=x^2/8+\cdots$. A north force therefore projects with $1/(2\pi)$ onto each horizontal mode. For a unit isotropic moment the horizontal coefficient is $(\lambda_s/L_s-1)k/(2\pi)$. Writing $C=1/(2\pi)$ gives every nonzero entry below.

$$
\begin{array}{c|cc|rrrrrr}
 &m&\chi &[U]&[E]&[V]&[F]&[W]&[G]\\\hline
\mathrm{mss}&2&-1&0&0&0&kC&0&-kC\\
\mathrm{mds}&1&1&0&0&-C/\mu_s&0&-C/\mu_s&0\\
\mathrm{mcl}&0&1&-C/L_s&0&0&kC(3/2-2\mu_s/L_s)&0&0\\
\mathrm{iso}&0&1&-C/L_s&0&0&-2kC\mu_s/L_s&0&0\\
\mathrm{fz}&0&1&0&C&0&0&0&0\\
\mathrm{fx}&1&1&0&0&0&C&0&C
\end{array}
$$

### Six tables for nine source components

Set $I=\operatorname{tr}M/3$, $D=(M_{NN}-M_{EE})/2$. Removing $I$ times the identity leaves the vertical compensated dipole $(M_{DD}-I)\operatorname{diag}(-1/2,-1/2,1)$, the horizontal term $D\operatorname{diag}(1,-1,0)$ and the three symmetric cross terms. The two horizontal shear orientations rotate at twice the azimuth. The vertical shear pair and the horizontal force pair each rotate at the azimuth itself. Let $c=\cos\theta$, $s=\sin\theta$ with azimuth clockwise from north. The longitudinal and transverse weights become

$$
\begin{array}{c|ll}
 &p&q\\\hline
\mathrm{mss}&M_{NE}\sin2\theta+D\cos2\theta&M_{NE}\cos2\theta-D\sin2\theta\\
\mathrm{mds}&M_{ND}c+M_{ED}s&M_{ND}s-M_{ED}c\\
\mathrm{mcl}&M_{DD}-I&0\\
\mathrm{iso}&I&0\\
\mathrm{fz}&P_D&0\\
\mathrm{fx}&P_Nc+P_Es&P_Ns-P_Ec
\end{array}
$$

The moment rows are normalized per N m and the force rows per N. Off-diagonal entries already describe both symmetric positions. Multiplying these tables by source rigidity a second time gives incorrect units. The SHEAR branch instead builds three responses for unit potency with $M_0=\mu_s D_{\rm slip}\,\Delta A$. A shear tensor $M_0(\mathbf b\mathbf n^T+\mathbf n\mathbf b^T)$ has zero trace because slip and normal are perpendicular. This explains why a five-mechanism dislocation library loses the isotropic term.

### Inverse transform, axis and observables

Define $J=J_m(x)$, $x=kr$, $H=mJ/x$ and $\mathcal I[g]=\int_0^\infty g\,k\,dk$. In the following expressions $J'$ is differentiated with respect to $x$. Expanding the two horizontal gradients in polar coordinates gives the radial coefficients

$$
\begin{aligned}
 Z&=\mathcal I[UJ],\quad R=\mathcal I[VJ'+\chi WH],\quad
 T=-\mathcal I[\chi VH+WJ'],\\
 e_{\theta\theta}&=(R+\chi mT)/r,\qquad
 e_{rr}=-\mathcal I[kVJ]-e_{\theta\theta},\\
 e_{r\theta}&=\tfrac12\mathcal I[kWJ]-(\chi mR+T)/r,\\
 e_{zz}&=(\mathcal I[EJ]-\lambda_r(e_{rr}+e_{\theta\theta}))/L_r,\\
 2\mu_r e_{rz}&=\mathcal I[FJ'+\chi GH],\quad
 2\mu_r e_{\theta z}=-\mathcal I[\chi FH+GJ'],\\
 g_r&=\mathcal I[kUJ'],\quad
 (u_r,u_\theta,u_z)=(pR,qT,pZ).
\end{aligned}
$$

The subscript $r$ on an elastic constant denotes the receiver layer. Multiply normal strains and $e_{rz}$ by $p$, and $e_{r\theta},e_{\theta z}$ by $q$. The vertical displacement gradient is $(p g_r,-\chi m qZ/r)$. Order one has $Z/r\to g_r(0)$, order two has $Z=O(r^2)$, and order zero is independent of azimuth. Thus the axis needs no division by zero. In FULL, for an order-two vertical displacement the first radial interval uses $(r/\Delta r)^2 Z(\Delta r)$ when the grid starts at zero. The other entries use linear interpolation in radius and source depth. If $a,b$ are fractional offsets, the four weights are $(1-a)(1-b),a(1-b),(1-a)b,ab$.

Rotate back to north, east and down for every source before summing. With $Q$ mapping cylindrical components to NED and $e$ the weighted strain in that frame, the outputs follow from the tensor transformation, Hooke’s law and the definition of shear strain.

$$
\begin{aligned}
 Q&=\begin{pmatrix}c&-s&0\\s&c&0\\0&0&1\end{pmatrix},\qquad
 \mathbf u=Q(pR,qT,pZ)^{\mathsf T},\\
 \varepsilon&=QeQ^{\mathsf T},\qquad
 \sigma=\lambda_r\operatorname{tr}(\varepsilon)\mathbf 1+2\mu_r\varepsilon,\\
 \tau_a&=\partial_z u_a=2\varepsilon_{az}-\partial_a u_z,\qquad a=N,E .
\end{aligned}
$$

Each station row starts with north and east in metres. Displacement is N, E, D in m. Strain and stress use NN, EE, DD, NE, ED, DN, with tensor shear strain and tension-positive stress in Pa. Tilt is N, E in radians. On the free surface the normal and shear tractions vanish. The order of the six output components differs from the moment input order.

### Resolution and numerical checks

In FULL the numerical taper is $\exp[-(k a_r)^2]$ with $a_r=\max(\Delta r/2,\Delta z_s/2,10^{-3}r)$. A force has $U$ or $V$ of order $1/k$ at small $k$. The product with the measure need not vanish there, so force integration samples interval midpoints. At equal depths a moment may have a constant high-wavenumber displacement limit. After a plateau check the solver subtracts that limit, integrates the residual and restores the analytic inverse. This subtraction does not apply to the force spectrum. Refine both grids and vary the sampling parameter, particularly when the distance is only a few cells. Coincidence is singular. FULL rejects requests whose interpolation needs that node, including requests inside its cell.

An independent check uses surface-load reciprocity in a uniform half-space. Let $B$ give displacement at $x=(x_s-x_r,y_s-y_r,h)$ from a unit surface load, $R=|x|$, $d=1-2\nu$, $C_0=4\pi\mu$. The surface response to a buried force is $G=B^{\mathsf T}$. Differentiating with respect to **source** coordinates gives the moment response.

$$
\begin{aligned}
 C_0 B_{ab}&=\delta_{ab}/R+x_a x_b/R^3
 +d\left(\frac{\delta_{ab}}{R+h}-\frac{x_ax_b}{R(R+h)^2}\right),\\
 C_0 B_{za}&=h x_a/R^3+d x_a/[R(R+h)],\\
 C_0 B_{az}&=h x_a/R^3-d x_a/[R(R+h)],\\
 C_0 B_{zz}&=2(1-\nu)/R+h^2/R^3,\\
 u_i&=G_{ij}P_j+\partial_{s_k}G_{ij}M_{jk}.
\end{aligned}
$$

The numerical check evaluates source derivatives by complex steps and receiver derivatives by centered fourth-order differences. At the surface $\varepsilon_{az}=0$ and $\varepsilon_{zz}=-\lambda(\varepsilon_{NN}+\varepsilon_{EE})/L$. With a source at 6 km, eight receivers at ranges up to 10 km and 50 m spacing in both table axes, the largest relative $L_2$ errors over the nine unit sources were 0.030% for displacement, 0.049% for strain, 0.049% for stress and 0.052% for tilt. These values characterize that grid and model.

### Implementation map

| Routine | Responsibility |
| --- | --- |
| `edstat2027.f`, `edbuild.f`, `edsynth.f` | Read the common header once and execute the requested stages. |
| `edgsublay.f`, `edglayer.f` | Subdivide gradients and insert source and receiver interfaces. |
| `edgmoment.f` | Set the six jump vectors and powers of wavenumber. |
| `edghask.f`, `edgpsv.f`, `edgsh.f`, `edgkern.f` | Propagate the two wave systems and match the discontinuity. |
| `edgwvint.f` | Invert the Hankel transform and apply axis limits. |
| `edcfull.f` | Interpolate the six tables, weight the harmonics and rotate the fields. |
| `edcdisc.f`, `edcgrn.f`, `okada.f` | Discretize shear faults or use the analytical solution. |
| `edcoutput.f` | Form stresses and write the four fields. |
