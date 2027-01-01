# EDCMP derivation from fault slip to static deformation

EDCMP computes displacement and its spatial derivatives on a horizontal observation plane. In a layered medium it sums interpolated [EDGRN Green functions](edgrn-derivation.md) over fault patches. In a homogeneous half-space it evaluates the analytical solution for each rectangle or point. Both paths return displacement, strain, stress and tilt. The [worked example](edgrn_edcmp.md) uses the layered path.

## 1. Geometry and slip

Use a right-handed north, east, down frame $(x,y,z)$, with the surface at $z=0$. The upper edge starts at $\mathbf a=(x_s,y_s,z_s)$. Strike $\phi$ increases clockwise from north. Dip $\delta$ is measured down from horizontal to the right of strike. Angles enter the program in degrees. The formulas use radians and the following unit vectors.

$$
\begin{aligned}
\mathbf t&=(\cos\phi,\sin\phi,0),\\
\mathbf d&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf d\times\mathbf t\\
&=(-\sin\phi\sin\delta,\cos\phi\sin\delta,-\cos\delta).
\end{aligned}
\tag{1}
$$

At distances $l$ along strike and $w$ down dip, the source position and slip vector are

$$
\begin{aligned}
\boldsymbol\xi(l,w)&=\mathbf a+l\mathbf t+w\mathbf d,\\
\mathbf b&=D\mathbf s,\qquad
\mathbf s=\cos\gamma\,\mathbf t-\sin\gamma\,\mathbf d .
\end{aligned}
\tag{2}
$$

The rectangle spans $0\le l\le L$ and $0\le w\le W$. Positive rake $\gamma=90^\circ$ gives up-dip slip for $D>0$. The area element is $dl\,dw$ because $\mathbf t$ and $\mathbf d$ are orthonormal.

## 2. Static equilibrium and equivalent moments

The static limit of linear momentum balance sets acceleration to zero. With an imposed slip discontinuity, separate the singular strain of the cut from total strain. Write $\delta_\Sigma$ for the surface delta distribution on fault $\Sigma$, defined by $\int_V f\delta_\Sigma\,dV=\int_{\Sigma\cap V}f\,dA$.

$$
\begin{aligned}
\varepsilon_{ij}&=\tfrac12(\partial_j u_i+\partial_i u_j),\\
\varepsilon^*_{ij}&=\tfrac12(b_i n_j+b_j n_i)\delta_\Sigma,\\
\sigma_{ij}&=C_{ijkl}(\varepsilon_{kl}-\varepsilon^*_{kl}),\\
\partial_j\sigma_{ij}&=0 .
\end{aligned}
\tag{3}
$$

For isotropic elasticity $C_{ijkl}=\lambda\delta_{ij}\delta_{kl}+\mu(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})$. Collect the source term on the right of the positive elastic operator. Repeated indices imply summation.

$$
\begin{aligned}
(\mathcal L\mathbf u)_i
&=-\partial_j(C_{ijkl}\partial_l u_k)\\
&=-\partial_j(m_{ij}\delta_\Sigma),\\
m_{ij}
&=\lambda_s(\mathbf b\cdot\mathbf n)\delta_{ij}
+\mu_s(b_i n_j+b_j n_i).
\end{aligned}
\tag{4}
$$

The subscript $s$ denotes the source material. Pure shear has $\mathbf b\cdot\mathbf n=0$. Define $S_{ij}=s_i n_j+s_j n_i$. Then $\mathrm{tr}\,S=0$ and $S:S=2$. A uniform patch of area $\Delta A$ has potency $P=D\Delta A$ in m³, moment tensor $M=\mu_s P S$ in N m and scalar moment $M_0=\sqrt{M:M/2}=\mu_s|P|$.

Let $G_{ki}(\mathbf x,\boldsymbol\xi)$ be displacement $k$ at $\mathbf x$ due to a unit force in direction $i$ at $\boldsymbol\xi$. It satisfies zero surface traction, welded interface conditions and decay at depth. Substituting (4) in the Green representation and integrating the distributional derivative by parts gives

$$
\begin{aligned}
u_k(\mathbf x)&=\int_\Sigma m_{ij}(\boldsymbol\xi)
\,\partial_{\xi_j}G_{ki}(\mathbf x,\boldsymbol\xi)\,dA,\\
\partial_{x_h}u_k&=\int_\Sigma m_{ij}
\,\partial_{x_h}\partial_{\xi_j}G_{ki}\,dA.
\end{aligned}
\tag{5}
$$

The first derivative acts on the source coordinate. The second acts on the receiver. This distinction fixes the sign of the double couple and permits strain to be tabulated directly away from the fault.

## 3. Midpoint quadrature on the fault

For a layered model, let $\Delta r,\Delta z$ be the radial and source-depth spacings of the Green tables. The horizontal projection of a unit step down dip is at most one and its vertical projection is $\sin\delta$. Thus `edcdisc.f` chooses target spacings

$$
h_l=\Delta r,\qquad
h_w=
\begin{cases}
\min(\Delta r,\Delta z/\sin\delta),&\delta>0,\\
\Delta r,&\delta=0 .
\end{cases}
\tag{6}
$$

$$
\begin{aligned}
N_l&=\max(1,\operatorname{nint}(L/h_l)),\\
N_w&=\max(1,\operatorname{nint}(W/h_w)),\\
a_l&=L/N_l,\qquad a_w=W/N_w,\\
\boldsymbol\xi_{ij}&=\boldsymbol\xi((i-\tfrac12)a_l,(j-\tfrac12)a_w).
\end{aligned}
\tag{7}
$$

Indices start at one. `idnint` rounds to the nearest integer, so the actual step can exceed its target. Each cell contributes $P_{ij}=D a_l a_w$. If $K_k=\mu_s S_{ab}\partial_{\xi_b}G_{ka}$, (5) reduces to

$$
u_k\simeq\sum_{i=1}^{N_l}\sum_{j=1}^{N_w}
P_{ij}\,K_k(\mathbf x,\boldsymbol\xi_{ij}).
\tag{8}
$$

The midpoint rule integrates constant slip exactly in area, $\sum P_{ij}=DLW$. For smooth kernels its error decreases quadratically with the cell lengths. Refine both axes near interfaces or near a receiver. For a line, multiply the input slip parameter (m²) by the nonzero cell length only. For a point the input already has units of m³. Multiple rectangles contribute by linear superposition.

## 4. Three tables for five independent source components

In `edcgrn.f` the files `edgrn.ss`, `edgrn.ds` and `edgrn.cl` share a header

$$
(n_r,r_1,r_2,n_z,z_1,z_2,z_r,\lambda_r,\mu_r).
\tag{9}
$$

Here 1 and 2 denote the lower and upper endpoints of each grid. Each file contains all radii at one source depth before the next depth. EDCMP checks that the grids, observation depth $z_r$ and receiver Lamé constants agree. Use metres and pascals. For unit potency, the two shear files have ten values per node. The file order is

$$
\begin{aligned}
&(u_z,u_r,u_\theta,\varepsilon_{zz},\varepsilon_{rr},\\
&\quad\varepsilon_{\theta\theta},\varepsilon_{zr},
\varepsilon_{r\theta},\varepsilon_{\theta z},\partial_r u_z).
\end{aligned}
\tag{10}
$$

The axisymmetric `cl` table omits $u_\theta,\varepsilon_{r\theta},\varepsilon_{\theta z}$. Its source is $\mathrm{diag}(-1/2,-1/2,1)$. Each cell needs five coefficients, obtained by resolving the symmetric trace-free $S$ of (4).

$$
\begin{aligned}
(p_1,p_2,p_3)&=P(S_{xy},S_{xz},S_{zz}),\\
(p_4,p_5)&=P((S_{xx}-S_{yy})/2,S_{yz}),\\
P S&=\begin{pmatrix}
p_4-p_3/2&p_1&p_2\\
p_1&-p_4-p_3/2&p_5\\
p_2&p_5&p_3
\end{pmatrix}.
\end{aligned}
\tag{11}
$$

These are the five entries of `pmoment`. The EDGRN unit-potency calculation already includes the source rigidity. Multiplying (11) by $\mu_s$ again during table summation would count it twice.

## 5. Interpolation and azimuthal dependence

For each source–receiver pair put $r=\sqrt{(x-\xi_x)^2+(y-\xi_y)^2}$ and $\theta=\operatorname{atan2}(y-\xi_y,x-\xi_x)$. For $z_s'=\xi_z$ the normalized grid coordinates are

$$
\begin{aligned}
\Delta r&=(r_2-r_1)/(n_r-1),\\
\Delta z&=(z_2-z_1)/(n_z-1),\\
u&=\max(0,(r-r_1)/\Delta r),\\
v&=(z_s'-z_1)/\Delta z .
\end{aligned}
\tag{12}
$$

For $r>r_2$ or $z_s'\notin[z_1,z_2]$, EDCMP warns and skips that contribution. For $r\le r_1$ it uses the first radial node. Write $i=1+\lfloor u\rfloor$, $j=1+\lfloor v\rfloor$, $a=u-i+1$, $b=v-j+1$. Linear interpolation in radius followed by linear interpolation in depth gives, for each stored quantity $F$,

$$
\begin{aligned}
F_j(a)&=(1-a)F_{i,j}+aF_{i+1,j},\\
F_{j+1}(a)&=(1-a)F_{i,j+1}+aF_{i+1,j+1},\\
\bar F&=(1-b)F_j(a)+bF_{j+1}(a).
\end{aligned}
\tag{13}
$$

This gives the four weights `w00`, `w10`, `w01`, `w11`. Their sum is one. At an upper endpoint the next node in that direction has zero weight. Allow room for the actual cell centres in both dimensions. At a material discontinuity, interpolating strain across layers can smooth a physical jump.

Take $\mathbf e_r=(\cos\theta,\sin\theta,0)$ and $\mathbf e_\theta=(-\sin\theta,\cos\theta,0)$. Projecting (11) onto these axes gives the radial and transverse factors for the two shear tables.

$$
\begin{aligned}
A_s&=p_1\sin2\theta+p_4\cos2\theta,\\
B_s&=p_1\cos2\theta-p_4\sin2\theta,\\
A_d&=p_2\cos\theta+p_5\sin\theta,\\
B_d&=p_2\sin\theta-p_5\cos\theta .
\end{aligned}
\tag{14}
$$

For example, $P S_{rr}=A_s-p_3/2$, $P S_{r\theta}=B_s$, $P S_{rz}=A_d$ and $P S_{\theta z}=-B_d$. The last minus sign follows the `ds` table convention. The axisymmetric contribution depends only on $p_3$. The two sets of columns therefore combine as

$$
\begin{aligned}
F&=A_s\bar F_{\rm ss}+A_d\bar F_{\rm ds}+p_3\bar F_{\rm cl},\\
F&\in\{u_z,u_r,\varepsilon_{zz},\varepsilon_{rr},
\varepsilon_{\theta\theta},\varepsilon_{zr},\partial_r u_z\},\\
H&=B_s\bar H_{\rm ss}+B_d\bar H_{\rm ds},\\
H&\in\{u_\theta,\varepsilon_{r\theta},\varepsilon_{\theta z}\}.
\end{aligned}
\tag{15}
$$

For $r>0$, differentiate the first line of (15) at fixed $r$ and $z_s'$. Since $A_s'=2B_s$ and $A_d'=-B_d$,

$$
g_r=\partial_r u_z,\qquad
g_\theta=\frac{2 B_s\bar u_{z,\rm ss}-B_d\bar u_{z,\rm ds}}{r}.
\tag{16}
$$

The radial derivative is assembled from the last column of each table by (15). Differentiating a piecewise linear displacement interpolant would give a different radial derivative.

### Tilt on the axis

Consider one cell with $r=0$ and $z_s'\ne z_r$. A smooth scalar field of azimuthal order $m$ starts at order $r^m$ because the corresponding Bessel function satisfies $J_m(kr)=O(r^m)$. The next term is two powers higher. The vertical displacement amplitudes therefore satisfy

$$
\begin{aligned}
u_{z,\rm ss}&=O(r^2),\\
u_{z,\rm ds}&=D_0 r+O(r^3),\\
u_{z,\rm cl}&=C_0+O(r^2).
\end{aligned}
$$

Only the dip-slip term can have a nonzero first derivative on the axis. To obtain its radial derivative $D_0$ and shear strain $E_0$, use columns 10 and 7 of `edgrn.ds` at the first radius $r_1=0$. Let $\zeta_j=z_1+(j-1)\Delta z$ be the depth of node $j$. With the depth weight $b$ from (13),

$$
\begin{aligned}
D_j&=(\partial_r u_z)_{\rm ds}(0,\zeta_j),\\
E_j&=(\varepsilon_{zr})_{\rm ds}(0,\zeta_j),\\
D_0&=(1-b)D_j+bD_{j+1},\\
E_0&=(1-b)E_j+bE_{j+1}.
\end{aligned}
$$

In (16) the limiting gradient is $(g_r,g_\theta)=D_0(A_d,-B_d)$. In the same basis the dip-slip shear amplitudes in columns 7 and 9 are equal and opposite on the axis. Rotating by (17) and using (19) gives the contribution of this cell in north and east coordinates,

$$
\begin{aligned}
(\partial_x u_z,\partial_y u_z)&=D_0(p_2,p_5),\\
(\varepsilon_{xz},\varepsilon_{yz})&=E_0(p_2,p_5),\\
(\tau_x,\tau_y)&=(2E_0-D_0)(p_2,p_5).
\end{aligned}
$$

The result is independent of the choice of azimuth. At $r=0$, `edcgrn.f` sets $\theta=0$, so `uzr` and `uzt` are $p_2D_0$ and $p_5D_0$. It forms tilt from the accumulated strains and gradients. For every $r>0$ it retains the four weights in (13) and the quotient in (16). At fixed grid spacing, the slope of the first displacement interval may differ from the tabulated derivative. Decreasing the query radius alone need not reproduce the axial result.

**Limits of the table.** For $r_1>0$ the first sample is off the axis. For $r_1=0$, if $z_r$ is inside the depth grid and within $0.01\Delta z$ of a source node, EDCMP replaces that node's first radial sample with its second. An axial estimate is approximate if the table starts at positive radius or if the replaced node contributes to the interpolation. A point source at the receiver itself is singular, even if the program returns finite values. Each call to `edcgrn` issues one warning on encountering the first such axial pair.

## 6. Cartesian strain, tilt and stress

A separate rotation is needed for each cell. Write $c=\cos\theta$, $s=\sin\theta$. In the order $(r,\theta,z)$ let

$$
Q=\begin{pmatrix}
c&-s&0\\s&c&0\\0&0&1
\end{pmatrix},\qquad
\mathbf g=(g_r,g_\theta,0)^T.
\tag{17}
$$

$$
\begin{aligned}
\mathbf u&=\sum Q\mathbf u^{\rm cyl},\\
\varepsilon&=\sum Q\varepsilon^{\rm cyl}Q^T,\\
(\partial_xu_z,\partial_yu_z,0)^T&=\sum Q\mathbf g .
\end{aligned}
\tag{18}
$$

For instance, one cell contributes $\varepsilon_{xy}=cs(\varepsilon_{rr}-\varepsilon_{\theta\theta})+(c^2-s^2)\varepsilon_{r\theta}$. These shear strains are tensor components. From $2\varepsilon_{iz}=\partial_z u_i+\partial_i u_z$ the tilt of a line initially directed down is

$$
\begin{aligned}
\tau_x&=\partial_z u_x=2\varepsilon_{xz}-\partial_xu_z,\\
\tau_y&=\partial_z u_y=2\varepsilon_{yz}-\partial_yu_z .
\end{aligned}
\tag{19}
$$

Away from the fault, (3) with $\varepsilon^*=0$ gives tensile-positive stress at the receiver.

$$
\sigma_{ij}=\lambda_r\,\mathrm{tr}(\varepsilon)\delta_{ij}
+2\mu_r\varepsilon_{ij}.
\tag{20}
$$

At $z_r=0$, `edcoutput.f` explicitly sets $\sigma_{zz},\sigma_{yz},\sigma_{zx}$ to zero. The free-surface condition then implies $\tau_i=-\partial_i u_z$ in a solid for $i=x,y$. For an independent numerical check of traction, reconstruct (20) from the strain output before imposing the three zeros.

## 7. Analytical solution in a homogeneous half-space

### From the elastic Green tensor to a corner sum

For a constant $\lambda,\mu$, the symbol of $\mathcal L$ in infinite space is $\mu k^2 I+(\lambda+\mu)\mathbf k\mathbf k^T$, with $k=|\mathbf k|$. Inverting its transverse and longitudinal eigenvalues gives

$$
\begin{aligned}
\alpha&=\frac{\lambda+\mu}{\lambda+2\mu},\\
\widehat G^\infty_{ij}
&=\frac{1}{\mu k^2}\left(\delta_{ij}-\alpha\frac{k_i k_j}{k^2}\right).
\end{aligned}
\tag{21}
$$

Use $\mathcal F^{-1}(k^{-2})=1/(4\pi R)$ and $\mathcal F^{-1}(k^{-4})=-R/(8\pi)$ up to an irrelevant constant, with $\mathbf R=\mathbf x-\boldsymbol\xi$ and $R=|\mathbf R|$. The second identity follows by applying $-\nabla^2$. Since $\partial_i\partial_jR=\delta_{ij}/R-R_iR_j/R^3$,

$$
G^\infty_{ij}=\frac{1}{8\pi\mu}
\left[(2-\alpha)\frac{\delta_{ij}}R
+\alpha\frac{R_iR_j}{R^3}\right].
\tag{22}
$$

Substitute (22) into (5). The trace term drops out, so the real source in an infinite medium contributes

$$
d\mathbf u^\infty=\frac{D\,dA}{8\pi}
\left[
2(1-\alpha)\frac{S\mathbf R}{R^3}
+3\alpha\frac{\mathbf R(\mathbf R^TS\mathbf R)}{R^5}
\right].
\tag{23}
$$

For the half-space, add a field with zero body force whose surface traction cancels the traction of (23). In the horizontal Fourier domain a decaying shear mode is proportional to $e^{k_h Z}$ for upward coordinate $Z\le0$. Coupling horizontal and vertical displacement gives a double root $k_h$ of the static characteristic equation and adds $Z e^{k_h Z}$. This explains why the image contribution contains a term linear in the observation height as well as an ordinary reflected term. [Okada (1992), equations 1–3 and tables 2–9](https://www.bosai.go.jp/e/pdf/Okada_1992_BSSA.pdf) evaluates these terms analytically. The following formulas specialize the solution to the two shear components used by EDCMP.

The transformation in `okada.f` sends north, east, down to strike, horizontal left of strike, up. Set $h=z_s$ and

$$
\begin{aligned}
O&=\begin{pmatrix}
\cos\phi&\sin\phi&0\\
\sin\phi&-\cos\phi&0\\
0&0&-1
\end{pmatrix},\\
(X,Y,Z)^T&=O(x-x_s,y-y_s,z_r)^T.
\end{aligned}
\tag{24}
$$

The fault spans $l\in[0,L]$ and the **up-dip** coordinate $b\in[-W,0]$. Set $s=\sin\delta$, $c=\cos\delta$. At any corner, define $D_+=h+Z$ for the real source and $D_-=h-Z$ for the image. For either $D_\pm$ use

$$
\begin{aligned}
\xi&=X-l,\quad \eta=Yc+D_\pm s-b,\\
q&=Ys-D_\pm c,\quad R=\sqrt{\xi^2+\eta^2+q^2},\\
y'&=\eta c+q s,\quad d=\eta s-q c .
\end{aligned}
\tag{25}
$$

If the integrand is $\partial_\xi\partial_\eta F$, then the two minus signs in $\partial_l=-\partial_\xi$ and $\partial_b=-\partial_\eta$ cancel. Applying the fundamental theorem twice gives the exact integral for uniform slip.

$$
\begin{aligned}
[F]&=F(0,-W)-F(L,-W)\\
&\quad-F(0,0)+F(L,0).
\end{aligned}
\tag{26}
$$

The arguments of $F$ in (26) are $(l,b)$. For example, $\partial_\eta\log(R+\eta)=1/R$ and $\partial_\xi\partial_\eta\arctan(\xi\eta/(qR))=q/R^3$ on a smooth branch. These integrals and their derivatives produce the logarithms, angles and rational functions below.

### Shear primitives in DC3D

Define the rotation $T$ from the dipping frame and the reflection $J$ of its output vertical component. Let $F_+$ and $F_-$ mean that (25) uses $D_+$ and $D_-$, respectively. For $k=s,d$ denoting strike slip and dip slip, form the local unit-slip functions

$$
\begin{aligned}
T&=\begin{pmatrix}1&0&0\\0&c&-s\\0&s&c\end{pmatrix},
\quad J=\mathrm{diag}(1,1,-1),\\
F_k&=T(A_{k,-}-A_{k,+}+B_{k,-})\\
&\quad+ZJT C_{k,-},\\
\mathbf u^{\rm loc}&=\frac{D}{2\pi}
\left(\cos\gamma[F_s]+\sin\gamma[F_d]\right).
\end{aligned}
\tag{27}
$$

Here $A,B,C$ correspond to `UA`, `UB`, `UC`. At $Z=0$ the two $A$ terms cancel and the $ZC$ term vanishes in displacement. Its vertical derivative remains. The following auxiliary quantities correspond to `DCCON0` and `DCCON2`.

$$
\begin{aligned}
a_1&=(1-\alpha)/2,\quad a_2=\alpha/2,\\
a_3&=(1-\alpha)/\alpha,\quad
a_4=1-\alpha,\quad a_5=\alpha,\\
\Theta&=\arctan\frac{\xi\eta}{qR},\qquad H=R+d,\\
L_v&=\log(R+v),\quad P_v=\frac1{R(R+v)},\\
K_v&=\frac{2R+v}{R}P_v^2,\qquad v\in\{\xi,\eta\}.
\end{aligned}
\tag{28}
$$

$$
A_s=\begin{pmatrix}
\Theta/2+a_2\xi qP_\eta\\
a_2 q/R\\
a_1 L_\eta-a_2 q^2P_\eta
\end{pmatrix},\qquad
A_d=\begin{pmatrix}
a_2 q/R\\
\Theta/2+a_2\eta qP_\xi\\
a_1 L_\xi-a_2 q^2P_\xi
\end{pmatrix}.
\tag{29}
$$

For $c\ne0$ use $V=\sqrt{\xi^2+q^2}$ and

$$
\begin{aligned}
I_3&=\frac{y'c/H-L_\eta+s\log H}{c^2},\\
B_*&=\frac{\eta(V+qc)+V(R+V)s}{\xi(R+V)c},\\
I_4&=\frac{\xi sc/H+2\arctan B_*}{c^2}.
\end{aligned}
\tag{30}
$$

At $\xi=0$ this branch sets $I_4=0$. For $|c|<10^{-6}$ the code sets $c=0$, $s=\operatorname{sgn}(s)$ and uses the vertical-fault limits

$$
I_3=\tfrac12(\eta/H+y'q/H^2-L_\eta),\qquad
I_4=\frac{\xi y'}{2H^2}.
\tag{31}
$$

For either branch, $I_1=-\xi c/H-sI_4$ and $I_2=\log H+sI_3$. The remaining shear primitives are

$$
\begin{aligned}
B_s&=\begin{pmatrix}
-\xi qP_\eta-\Theta-a_3 I_1s\\
-q/R+a_3 y's/H\\
q^2P_\eta-a_3 I_2s
\end{pmatrix},\\[3pt]
B_d&=\begin{pmatrix}
-q/R+a_3 I_3sc\\
-\eta qP_\xi-\Theta-a_3\xi sc/H\\
q^2P_\xi+a_3 I_4sc
\end{pmatrix}.
\end{aligned}
\tag{32}
$$

$$
C_*=d+Z,\qquad
Z_*=\frac{s}{R^3}-(qc-Z)K_\eta .
\tag{33}
$$

$$
C_s=\begin{pmatrix}
a_4\xi P_\eta c-a_5\xi q Z_*\\
a_4(c/R+2qP_\eta s)-a_5 C_* q/R^3\\
a_4qP_\eta c-a_5(C_*\eta/R^3-ZP_\eta+\xi^2 Z_*)
\end{pmatrix}.
\tag{34}
$$

$$
C_d=\begin{pmatrix}
a_4 c/R-qP_\eta s-a_5 C_* q/R^3\\
a_4 y'P_\xi-a_5 C_*\eta q K_\xi\\
-dP_\xi-\xi P_\eta s-a_5 C_*(P_\xi-q^2 K_\xi)
\end{pmatrix}.
\tag{35}
$$

The scalar azimuthal weights in (14) and the vector primitives in (29)–(35) belong to separate branches. At $q=0$, `DCCON2` takes $\Theta=0$. On the negative extensions where $R+v$ tends to zero it uses $-\log(R-v)$ and sets the corresponding $P_v,K_v$ to zero in the paired corner formula. These conventions apply to the corner difference as a whole.

### Spatial derivatives, point sources and line sources

Differentiate (25)–(27) at fixed source coordinates. For any scalar component $f(\xi,\eta,q,Z)$,

$$
\begin{aligned}
\partial_X f_\pm&=f_\xi,\\
\partial_Y f_\pm&=c f_\eta+s f_q,\\
\partial_Z f_\pm&=\pm(s f_\eta-c f_q)+f_{Z,\rm explicit}.
\end{aligned}
\tag{36}
$$

In particular $\partial_Z(ZJT C_-)=JT C_-+ZJT\partial_Z C_-$. If $H^{\rm loc}_{ij}=\partial_j u_i^{\rm loc}$, the program uses $\mathbf u=O^T\mathbf u^{\rm loc}$ and $H=O^T H^{\rm loc}O$. The symmetric part of $H$ is strain and $(H_{xz},H_{yz})$ gives tilt. Stress again follows from (20).

As $L,W$ tend to zero at fixed $P=DLW$, the area average of the kernel tends to its value at the source. Thus the point displacement follows from (27) by replacing $D[F_k]$ with $P\,\partial_\xi\partial_\eta F_k$ at $l=b=0$. `DC3D0` evaluates this limit directly, with potencies $(P\cos\gamma,P\sin\gamma,0,0)$. For a line `okada.f` replaces the missing dimension by $10^{-6}$ times the other dimension and divides the slip parameter by that small length to conserve potency.

A receiver at a point source or on a fault edge can give `IRET=1` and zero components. The wrapper continues summation. Such zeros cannot establish a physical null. The Okada interface uses single-precision arguments and return values, with double-precision internal expressions and accumulation in EDCMP.

## 8. The five Python basis mechanisms and physical units

`create_edcmp.py` puts receivers due north of the origin and runs five mechanisms. Their unit tensors follow by substituting the three angles into (1)–(4). Write $E_{ij}=\mathbf e_i\mathbf e_j^T$ and $B_{ij}=E_{ij}+E_{ji}$ for $i\ne j$.

| `mt_ind` | Strike, dip, rake (°) | Unit tensor in the reference frame |
| --- | --- | --- |
| 0 | 315, 90, 0 | $E_{11}-E_{22}$ |
| 1 | 0, 90, 0 | $B_{12}$ |
| 2 | 0, 0, 180 | $B_{13}$ |
| 3 | 0, 45, −90 | $E_{22}-E_{33}$ |
| 4 | 0, 0, 90 | $B_{23}$ |

The layered builder uses a 1 m square with 1 m slip and the specified depth at its upper edge. For a single cell its centre is deeper by $\tfrac12\sin\delta$ metres. The homogeneous builder uses a 1 m³ point. These two source representations can differ near the fault even in identical material.

For a receiver at azimuth $\psi$, rotate the NED mechanism into the north-profile frame with $M'=Q(\psi)^T M Q(\psi)$ using (17). The default `check_convert_pure_dp=True` extracts a double couple and reconstructs a unit tensor $m$. Setting it to `False` uses $m=M'/\sqrt{M':M'/2}$. For a trace-free tensor the five weights are

$$
\begin{aligned}
\mathbf w&=(m_{11},m_{12},m_{13},m_{11}+m_{22},m_{23}),\\
\mathbf v&=\sum_{j=0}^4 w_j\,\mathbf v^{(j)} .
\end{aligned}
\tag{37}
$$

Indeed, combining basis 0 and 3 gives the diagonal $(m_{11},m_{22},-m_{11}-m_{22})$. An independent isotropic moment cannot be represented. With `check_convert_pure_dp=False`, use only trace-free inputs. For example, the five weights would turn a tensor proportional to the identity into a spurious response proportional to $\mathrm{diag}(1,1,-2)$. This five-mechanism reader cannot represent a single force. Use [EDSTAT2027 FULL](edstat2027.md) for forces or nonzero trace. The five Python weights refer to separate simulations, whereas (11) weights the angular parts of three EDGRN tables inside a single simulation.

The readers select the nearest stored source depth, receiver depth and distance. Equation (13) is used **inside Fortran** during library construction. For displacement, the north-profile output $(v_x,v_y,v_z)$ becomes $(R,T,U)=(v_x,-v_y,-v_z)$. Tensor components transform on both indices with $J_0=\mathrm{diag}(1,-1,-1)$. To produce east, north, up output, apply

$$
\begin{aligned}
B&=\begin{pmatrix}
\sin\psi&-\cos\psi&0\\
\cos\psi&\sin\psi&0\\
0&0&1
\end{pmatrix},\\
\mathbf u_{\rm ENU}&=BJ_0\mathbf v,\\
\sigma_{\rm ENU}&=(BJ_0)\sigma_{\rm ref}(BJ_0)^T .
\end{aligned}
\tag{38}
$$

Strain follows the same tensor rule. Tilt uses only the horizontal block and keeps the downward derivative in (19).

| Quantity | EDCMP file after $x,y$ | Python `rotate=True` | Unit after scaling |
| --- | --- | --- | --- |
| Displacement | $x,y,z$ | E, N, U | m |
| Strain | $xx,yy,zz,xy,yz,zx$ | EE, EN, EU, NN, NU, UU | dimensionless |
| Stress | $xx,yy,zz,xy,yz,zx$ | EE, EN, EU, NN, NU, UU | Pa |
| Tilt | $\partial_z u_x,\partial_z u_y$ | E, N | rad |

The readers normalize the mechanism even when the input includes a moment. With `times_mu=False` and no area or slip supplied, multiply the returned kernel by $M_0$ in N m. The reader divides by $\mu_s=10^9\rho V_S^2$ in Pa for density in g/cm³ and speed in km/s. Match `model_name` to the source model. Alternatively, use `times_mu=True` and scale the unit-potency response by $10^6 A_{\rm km^2}D_{\rm m}$. The bulk reader can apply both factors using `area_km_sq_arr` and `slip_m_arr`. Use just one scaling path.

## 9. Code map and checks

| File or routine | Role | Equations |
| --- | --- | --- |
| `edcmain.f` | Read stations, profiles or grids and select the medium | (1)–(2), (9), (24) |
| `edcdisc.f` | Place cell centres and compute five source weights | (1)–(2), (6)–(8), (11) |
| `edcgrn.f` | Read tables, interpolate, sum, rotate and form tilt | (9)–(19) |
| `okada.f`, `dc3d.f`, `dc3d0.f` | Rotate to fault coordinates, calculate analytical fields and derivatives, rotate back | (21)–(36) |
| `edcoutput.f` | Convert strain to stress and write selected columns | (19)–(20) |
| `create_edcmp.py`, `read_edcmp.py` | Create and combine the five reference mechanisms | (37)–(38) |

A useful check is a vertical strike-slip fault with $\phi=\gamma=0$, $\delta=90^\circ$. Equation (11) leaves just $p_1=P$. Due north of a cell, (14) gives $A_s=0$ and $B_s=P$. Only the transverse group in (15) survives. Reversing slip must reverse every output.

For a homogeneous test, use the same finite rectangle or the same point potency in both Fortran branches. The Python builders use different geometries by default, a 1 m square in the layered branch and a point in the homogeneous branch. Avoid fault edges, inspect the warnings and vary the table spacing and fault subdivision separately.

**Independent check on the axis.** Place a point source at depth $h>0$ directly below a free surface receiver in a homogeneous half-space. Choose $h$ at a source depth node. The unit-potency $xz$ component of `DC3D0` gives the unsmoothed radial amplitude

$$
u_{z,\rm ds}(r)=\frac{3h^2r}{2\pi(r^2+h^2)^{5/2}}.
$$

The surface shear traction vanishes, so $E_0=0$. Differentiating at $r=0$ gives $D_0=3/(2\pi h^3)$. Thus the two tilt components are $-3(p_2,p_5)/(2\pi h^3)$ before smoothing.

For a direct comparison with EDGRN, include its Gaussian smoothing radius $a_*=\max(\Delta r/2,\Delta z/2,0.01h)$ on the axis. The radial amplitude above is $-h\,\partial_r$ applied to $h/[2\pi(r^2+h^2)^{3/2}]$, whose horizontal Fourier transform is $e^{-kh}$. Multiplying the spectrum by $e^{-(ka_*)^2}$ and using $J_1'(0)=1/2$ gives the reference derivative with $t=kh$,

$$
D_{\rm smooth}=\frac{1}{4\pi h^3}
\int_0^\infty t^3 e^{-t-(a_* t/h)^2}\,dt .
$$

Use this value in place of $D_0$ to check the smoothed table. Even as both grid spacings decrease, the radius remains at least $0.01h$. See section 8 of the [EDGRN derivation](edgrn-derivation.md).

The layered formulation follows [Wang, Lorenzo-Martín and Roth (2003)](https://doi.org/10.1016/S0098-3004%2802%2900111-5). The [NIED DC3D and DC3D0 documentation](https://www.bosai.go.jp/information/dc3d_e.html) gives the general analytical source conventions and complementary derivations.
