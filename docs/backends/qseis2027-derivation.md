# QSEIS2027 mathematical derivation

Start with linear momentum balance and separate the P–SV and SH systems in horizontal wavenumber space. Section 7 shows how one source match determines the field at several depths. Section 10 converts local displacement and traction into stress and other observables.

[User guide](qseis2027.md) · [Fortran source](https://github.com/Zhou-Jiangcheng/qseis2027) · [Finite-fault synthesis](finite-fault.md)

[Wave equation](#qseis-waves) → [Propagation and sources](#qseis-propagation) → [Integration and stress](#qseis-integration) → [Finite sources](#qseis-finite) → [Code and references](#qseis-code)

(qseis-waves)=
## Wave equation and layered model

### 1  Green functions at multiple depths

Moving a receiver from the surface to a buried fault changes the material and interfaces along its path. A surface trace cannot simply be relabelled as a subsurface stress. QSEIS2027 solves for displacement and traction at each frequency and horizontal wavenumber, then recovers the state at each receiver.

Let $z_s$ denote source depth, $z_j$ receiver depth and $r_{ji}$ the distance of trace $i$ at depth $j$. For unit source $b$, the Green function of observable $a$ factors as

$$
G_{ab}(r_{ji},z_j,t)=\mathcal F^{-1}\!\left[W(f)\int_0^\infty \mathcal H_{a,j}(k,r_{ji})\,Y_b(z_j;k,f)\,k\,dk\right].\tag{1}
$$

Here $Y_b$ is a six-component spectral state. The operator $\mathcal H$ includes Bessel functions, spatial smoothing and conversion into observables. $W$ is the source spectrum. Later sections add time reduction, instrumentation and numerical corrections. The shared work is boundary propagation and source matching. Receiver state, distance, material, integration and inverse transform remain receiver specific.

### 1A  From momentum balance to elastic waves

Consider a small displacement $u_i(x,t)$ about a reference state initially at rest. Take any material volume $V$ with outward normal $n_j$ and force density $b_i$ in N/m³. Traction is $t_i=\sigma_{ij}n_j$, positive in tension. Repeated spatial indices are summed and two dots denote a second time derivative.

$$
\int_V\rho\ddot u_i\,dV=\int_{\partial V}\sigma_{ij}n_j\,dA+\int_V b_i\,dV.\tag{1a}
$$

Apply the divergence theorem to the surface term. Equality on arbitrary volumes gives the pointwise balance in smooth regions. Angular momentum balance without body couples also makes the stress symmetric.

$$
\rho\ddot u_i=\partial_j\sigma_{ij}+b_i,\qquad \sigma_{ij}=\sigma_{ji}.\tag{1b}
$$

#### From deformation to stress

A line element changes from $dx$ to $dx+du$. To first order in the displacement gradient only its symmetric part changes the squared length. Isotropic linear elasticity relates this strain to stress through the two Lamé parameters.

$$
\begin{aligned}|dx+du|^2-|dx|^2&\simeq2\varepsilon_{ij}dx_i\,dx_j,\quad \varepsilon_{ij}=\tfrac12(\partial_i u_j+\partial_j u_i),\\ \Theta&=\varepsilon_{kk}=\partial_k u_k,\qquad \sigma_{ij}=\lambda\Theta\delta_{ij}+2\mu\varepsilon_{ij}.\end{aligned}\tag{1c}
$$

Keep the coefficients inside derivatives until restricting the calculation to a homogeneous sublayer. Commuting derivatives of the smooth displacement then yields the elastic wave equation.

$$
\begin{aligned}\rho\ddot u_i-b_i&=\partial_i(\lambda\Theta)+\partial_j[\mu(\partial_i u_j+\partial_j u_i)]\\ &=\lambda\partial_i\Theta+\mu\partial_i\Theta+\mu\partial_j\partial_j u_i,\\ \rho\ddot{\mathbf u}&=(\lambda+\mu)\nabla\Theta+\mu\nabla^2\mathbf u+\mathbf b.\end{aligned}\tag{1d}
$$

The second line applies inside one layer. At an interface integrate (1b) across a thin pillbox. As its height tends to zero the opposite face tractions balance in the absence of a surface load. Welded solid interfaces also require equal displacement. Section 6 treats the source plane separately.

### 1B  Wave families and the Green tensor

Write $\mathbf c=\nabla\times\mathbf u$. Apply divergence and curl to (1d) within a homogeneous layer. Since $\nabla\times\nabla\Theta=0$, the compressional and rotational parts satisfy wave equations with different speeds.

$$
\begin{aligned}\rho\ddot\Theta&=(\lambda+2\mu)\nabla^2\Theta+\nabla\cdot\mathbf b,& v_P^2&=(\lambda+2\mu)/\rho,\\ \rho\ddot{\mathbf c}&=\mu\nabla^2\mathbf c+\nabla\times\mathbf b,& v_S^2&=\mu/\rho.\end{aligned}\tag{1e}
$$

#### Impulse and point sources

Let $\mathcal L$ denote inertia minus the divergence of stress. Column $j$ of the causal Green tensor gives the displacement from a unit point impulse in direction $j$. Use the same surface, interface and radiation conditions as the physical solution.

$$
\mathcal L_{i\ell}G_{\ell j}(x,x_s,t)=\delta_{ij}\delta_3(x-x_s)\delta(t),\qquad G_{ij}=0\ \ (t<0).\tag{1f}
$$

Superpose the impulses over space and time. For the moment source used in (19), integration by parts in the source coordinate cancels the minus sign on the derivative of the delta function. A star denotes time convolution.

$$
\begin{aligned}u_i(x,t)&=\int d^3x'\int G_{ij}(x,x',t-t')b_j(x',t')\,dt',\\ &=G_{ij}(x,x_s,\cdot)*F_j+\partial_{x_{s,k}}G_{ij}(x,x_s,\cdot)*M_{jk}.\end{aligned}\tag{1g}
$$

#### Horizontal wavenumbers

Horizontal layering leaves only the horizontal separation in the response. With inverse factor $e^{i\Omega t}$ a time derivative becomes $i\Omega$. In the horizontal inverse transform let $L=(\cos\varphi,\sin\varphi)$. The polar Jacobian supplies the $k$ in (1).

$$
\hat u_i(\mathbf r,z,\Omega)=\frac{1}{(2\pi)^2}\int_0^\infty k\,dk\int_0^{2\pi}\tilde u_i(k,\varphi,z,\Omega)e^{ikL\cdot\mathbf r}\,d\varphi.\tag{1h}
$$

For each $(\Omega,k)$ only depth derivatives remain. Section 3 introduces complex moduli and the frequency shift, Section 6A integrates over azimuth and Section 11 restores time dependence.

### 2  Model, flattening and receiver nodes

Use right-handed north, east, down coordinates. Depth increases downward and azimuth clockwise from north. The radial direction points away from the epicentre and the transverse direction follows increasing azimuth. Depth, speed and density enter in km, km/s and g/cm³ and are converted to m, m/s and kg/m³. Angles in the equations are radians.

#### Earth flattening

Take $R=6371$ km and $b=R-d$ at physical depth $d$. Integrating $dz=R\,dd/b$ gives computational depth. Transform model rows before subdividing layers, with density exponent $n_\rho=1$.

$$
z=R\ln(R/b),\qquad v'=vR/b,\qquad \rho'=\rho(b/R)^{n_\rho}.\tag{2}
$$

A surface arc $D=R\Delta$ spans $r_j=b_j\Delta$ at the receiver radius. With flattening, Python multiplies each group’s endpoints by $b_j/R$ and writes km to six decimals. Fortran accepts km directly. For degree inputs it performs the multiplication by $b_j\pi/180$ itself. Apply the correction once. Python keeps the original distances when flattening is off.

After flattening, source coefficients use source-layer parameters converted back to the physical radius. The integrated spectrum is multiplied by the following factor, where $b_s,b_j$ are source and receiver radii. The code uses $\delta=r_j/R$ here.

$$
C_j=\sqrt{(R/b_j)^{3-n_\rho}(R/b_s)^{5-n_\rho}\,\delta/\sin\delta},\qquad \lim_{\delta\to0}\delta/\sin\delta=1.\tag{3}
$$

#### From model rows to computational nodes

Repeated depths give the two sides of a discontinuity. For a gradient interval of thickness $H$, define $e_v=2|v_2-v_1|/(v_1+v_2)$. For a varying speed the subdivision count uses both half wavelength and allowed fractional change.

$$
N_v=\min\!\left(1+\left\lfloor\frac{4Hf_N}{v_1+v_2}\right\rfloor,1+\left\lfloor\frac{e_v}{\epsilon_v}\right\rfloor\right),\quad N=\max(N_P,N_S,1+\lfloor e_\rho/\epsilon_\rho\rfloor).\tag{4}
$$

Here $f_N$ is Nyquist frequency. Constant speeds give one subdivision. An interval starting in fluid skips the S-speed criterion. Resolutions are percentages, with 0.1% replacing nonpositive values. Speeds, density and quality factors are interpolated at sublayer midpoints. The final row defines the half-space. `qslayer.f` sorts and deduplicates layer tops, source and batch receiver depths and records receiver indices.

(qseis-propagation)=
## Propagation and source matching

### 3  From the wave equation to six state variables

Use the inverse transform $u(t)=\int\hat u(f)e^{i2\pi ft}\,df$. For a window $T$ and suppression factor $0<\eta<1$, set $f_i=\ln\eta/(2\pi T)<0$ and $\Omega=2\pi(f+i f_i)$. The constant-Q model in `qsqmodel.f` replaces the corresponding parenthesis by 1 for $Q\le0$ and also for S waves in fluids.

$$
\tilde v_P=v_P(1+i/2Q_P),\quad \tilde v_S=v_S(1+i/2Q_S),\quad \xi=\rho\tilde v_P^2,\quad \mu=\rho\tilde v_S^2,\quad \lambda=\xi-2\mu.\tag{5}
$$

In an isotropic homogeneous sublayer let $a=\rho\Omega^2$ and take tension positive. Away from body forces, momentum balance and the constitutive relation give

$$
\partial_j\sigma_{ij}+a u_i=0,\quad \varepsilon_{ij}=\tfrac12(\partial_i u_j+\partial_j u_i),\quad \sigma_{ij}=\lambda\delta_{ij}\nabla\!\cdot u+2\mu\varepsilon_{ij}.\tag{6}
$$

#### Horizontal spectral decomposition

For horizontal wavenumber $k>0$ choose a unit direction $L$ and $T_h=e_z\times L$. Factor out $\exp(ikL\cdot x_h)$ and write $u_z=U,\ u_L=iV,\ u_{T_h}=iW$. A prime denotes depth differentiation. Applying $\partial_L=ik$ gives the following spectral coefficients. Angular phases enter when converting to cylindrical harmonics.

$$
\begin{aligned}\nabla\!\cdot u&=U'-kV,& Z&=\sigma_{zz}=\xi U'-\lambda kV,\\ X&=\sigma_{zL}/i=\mu(V'+kU),& S&=\sigma_{zT_h}/i=\mu W'.\end{aligned}\tag{7}
$$

Vertical equilibrium gives $Z'=kX-aU$. Since $\sigma_{LL}=\lambda U'-\xi kV$, horizontal equilibrium gives $X'=-k\sigma_{LL}-aV$. Eliminating $U'$ separates P–SV and SH into

$$
\frac{d}{dz}\begin{bmatrix}U\\Z\\V\\X\end{bmatrix}=\begin{bmatrix}0&1/\xi&\lambda k/\xi&0\\-a&0&0&k\\-k&0&0&1/\mu\\0&-\lambda k/\xi&(\xi-\lambda^2/\xi)k^2-a&0\end{bmatrix}\begin{bmatrix}U\\Z\\V\\X\end{bmatrix}.\tag{8}
$$

$$
\frac{d}{dz}\begin{bmatrix}W\\S\end{bmatrix}=\begin{bmatrix}0&1/\mu\\\mu k^2-a&0\end{bmatrix}\begin{bmatrix}W\\S\end{bmatrix}.\tag{9}
$$

The array `y(1:6)` thus stores $(U,Z,V,X,W,S)$ in order. Displacement and traction are continuous across welded solid interfaces, so the same state passes across an interface. Strain and horizontal stress may jump.

### 3A  Elimination and modal roots

Set $D=d/dz$. Each plane wave in (1h) has $\partial_L=ik$ and $\partial_{T_h}=0$. Use the phases of Section 3 with column indices denoting derivative directions.

$$
\nabla\mathbf u=\begin{bmatrix}-kV&0&iDV\\-kW&0&iDW\\ikU&0&DU\end{bmatrix}_{(L,T_h,z)},\quad \sigma_{LL}=\lambda DU-\xi kV,\quad\sigma_{T_hL}=-\mu kW.\tag{9a}
$$

Symmetrizing the gradient in (6) yields (7). Expand momentum balance along $z,L,T_h$ and divide the two horizontal components by $i$.

$$
\begin{aligned}DZ+ik(iX)+aU&=0,& DU&=(Z+\lambda kV)/\xi,\\ DX+k\sigma_{LL}+aV&=0,& DV&=X/\mu-kU,\\ DS+k\sigma_{T_hL}+aW&=0,& DW&=S/\mu.\end{aligned}\tag{9b}
$$

Substituting the right column gives the traction derivatives in (8)–(9). Eliminating tractions instead gives two coupled second-order equations and one independent SH equation.

$$
\begin{aligned}(\xi D^2+a-\mu k^2)U-(\lambda+\mu)kDV&=0,\\(\lambda+\mu)kDU+(\mu D^2+a-\xi k^2)V&=0,\\(\mu D^2+a-\mu k^2)W&=0.\end{aligned}\tag{9c}
$$

#### Constructing the modal columns

Apply $D$ to $e^{s\zeta}$. The first two equations need a nontrivial null space. Subtract the product of the off-diagonal entries from the product of diagonal entries and use $\xi-\mu=\lambda+\mu$.

$$
\begin{aligned}0&=(\xi s^2+a-\mu k^2)(\mu s^2+a-\xi k^2)+(\lambda+\mu)^2k^2s^2\\&=[\xi(s^2-k^2)+a][\mu(s^2-k^2)+a].\end{aligned}\tag{9d}
$$

For the first factor take $s=\pm p$. The curl-free condition $DV=kU$ permits $(U,V)=(s,k)$. For the second take $s=\pm q$. Zero divergence $DU=kV$ permits $(U,V)=(k,s)$. Equation (7) then gives tractions $(A,Bs)$ and $(Bs,A)$, respectively, yielding (11). The SH pair is $(W,S)=(1,\mu s)$.

### 4  Modal basis and the low-frequency limit

Substitute $e^{s\zeta}$ into the state equations, with $\zeta$ a local depth. The P–SV characteristic polynomial is $(s^2-p^2)(s^2-q^2)$ and the SH polynomial is $s^2-q^2$. Use the principal complex square root with nonnegative real part as in `qswaveno.f`.

$$
p=\sqrt{k^2-a/\xi},\qquad q=\sqrt{k^2-a/\mu},\qquad A=2\mu k^2-a,\qquad B=2\mu k.\tag{10}
$$

Substitution into the displacement and traction relations gives two pairs of columns. Branch $\sigma=+1$ decays or radiates upward and $-1$ downward.

$$
P_\sigma=(\sigma p,A,k,\sigma Bp)^{\mathsf T},\qquad D_\sigma=(k,\sigma Bq,\sigma q,A)^{\mathsf T}.\tag{11}
$$

$$
E=[P_+,P_-,D_+,D_-],\quad y_P(\zeta)=E\,\operatorname{diag}(e^{p\zeta},e^{-p\zeta},e^{q\zeta},e^{-q\zeta})\,c.\tag{12}
$$

In `qsve2am.f`, adding and subtracting the paired P and SV amplitudes gives the inverse conversion on the dynamic branch.

$$
\begin{aligned}u&=(-AU+kX)/(2ap),& v&=(-Z+BV)/(2a),\\ w&=(-kZ+AV)/(2aq),& x&=(BU-X)/(2a),\\ c&=(u+v,-u+v,-w+x,w+x)^{\mathsf T}.&&\end{aligned}\tag{13}
$$

#### When the roots approach one another

As $a\to0$, both roots approach $k$ and the paired columns become linearly dependent. Put $\chi=(p-q)\zeta$ and $H_0=\xi k^2/a$. In `qsmatrix0.f` the first two columns are retained and the following divided differences still carry $e^{q\zeta},e^{-q\zeta}$ respectively. They form a basis $E_0(\zeta)$ of the same solution space.

$$
D_+^0=H_0(D_+-P_+ e^\chi),\qquad D_-^0=H_0(D_-+P_- e^{-\chi}).\tag{14}
$$

Rationalizing the differences and expanding the exponentials avoids cancellation.

$$
\begin{aligned}H_0(k-p)&=\frac{k^2}{k+p},\quad H_0(k-q)=\frac{\xi k^2}{\mu(k+q)},\\ H_0(1-e^{\pm\chi})&=\mp\frac{(\lambda+\mu)k^2\zeta}{\mu(p+q)}\sum_{n=0}^{\infty}\frac{(\pm\chi)^n}{(n+1)!}.\end{aligned}\tag{15}
$$

This basis is used only with surface mode 0, both SV directions active, $|p-q|\le0.1k$ and $|p-q|h\le0.1$ for thickness $h$. The series stops at a term of magnitude at most $10^{-12}$. Solve $E_0(0)c=y_P$ on entry and use $E_0(\pm h)$ at exit. Even at $f=0$ the imaginary frequency shift remains.

### 5  Boundary conditions and stable propagation

Let $H_\ell\in\mathbb C^{4\times2}$ and $t_\ell\in\mathbb C^2$ be the P–SV and SH bases at node $\ell$. Air density defaults to zero. The free surface imposes $Z=X=S=0$, so choose $H_1=[e_1,e_3]$ and $t_1=(1,0)^{\mathsf T}$. Only outgoing waves remain below, with $H_L=[P_-,D_-]$ and $t_L=(1,-\mu q)^{\mathsf T}$. Removing the free surface replaces the top basis by $[P_+,D_+]$ and $(1,\mu q)^{\mathsf T}$.

#### Cancelling growing exponentials

Take $d=+1$ from the top toward the source and $d=-1$ from the bottom toward the source. Define $I_+=(1,3)$ and $I_-=(2,4)$. Rows $I_d$ grow in the marching direction. Let $E_*$ denote the selected $E$ or $E_0$. At entry define

$$
C=E_*(0)^{-1}H_\ell,\quad O=(C_{I_d,:})^{-1},\quad M=CO,\quad D=\operatorname{diag}(e^{-ph},e^{-qh}).\tag{16}
$$

Then $M_{I_d,:}=I_2$. After right multiplication by $T_\ell=OD$ and propagation, the growing block becomes $D^{-1}I_2D=I_2$. The other block receives decay factors on both sides. The program constructs the exit amplitudes directly and never forms $D^{-1}$.

$$
M'_{I_d,:}=I_2,\qquad M'_{I_{-d},:}=D M_{I_{-d},:}D,\qquad H_{\ell+d}=E_*(dh)M'.\tag{17}
$$

This amounts to applying the physical propagator to $H_\ell T_\ell$. The array `orth` holds the inverse of the selected block and `step` holds $T_\ell$. The normalization produces an identity subblock. Euclidean orthogonality is not required.

#### Scalar normalization for SH

The equation $W''=q^2W$ gives a hyperbolic propagator. Multiply it by $g=e^{-qh}$ and use $g\cosh(qh)=(1+g^2)/2$ to eliminate large exponentials. The update in `qshksh.f` is

$$
t_{\ell+d}=\begin{bmatrix}c&s/(\mu q)\\\mu q s&c\end{bmatrix}t_\ell,\qquad c=(1+g^2)/2,\qquad s=d(1-g^2)/2.\tag{18}
$$

Save $g_\ell=g$ for receiver recovery. At each $(f,k)$ both marches end at the same source plane. At a material change, decompose the state again using the next layer’s parameters.

(qseis-sources)=

### 6  Point-source jumps and the six bases

In north, east, down coordinates write the force density as $f_i=F_i\delta_3-M_{ij}\partial_j\delta_3$. Define $[g]=g(z_s^-)-g(z_s^+)$ as the upper minus lower limit. Source parameters $\xi_s=\rho_s v_{P,s}^2$, $\mu_s=\rho_s v_{S,s}^2$ and $\lambda_s=\xi_s-2\mu_s$ are real in `qssource.f`.

#### Matching the distributional terms

The derivative of a piecewise smooth function contains $-[g]\delta(z-z_s)$. Matching the $\delta'$ coefficients in the divergence of stress gives $[u_z]=-M_{zz}/\xi_s$ and $[u_h]=-M_{hz}/\mu_s$. Next match the $\delta$ coefficients. In normal balance $M_{zL}$ cancels the singular shear traction. Horizontal balance retains coupling from the normal displacement jump.

$$
\begin{aligned}{}[U]&=-M_{zz}/\xi_s,&[Z]&=F_z,\\{}[V]&=iM_{Lz}/\mu_s,&[X]&=-iF_L-k(M_{LL}-\lambda_s M_{zz}/\xi_s),\\{}[W]&=iM_{T_hz}/\mu_s,&[S]&=-iF_{T_h}-k M_{T_h L}.\end{aligned}\tag{19}
$$

These are plane-wave coefficients from Section 3. Azimuthal integration contributes $i^m J_m(kr)$ for harmonic order $m$. The cylindrical SH basis uses $\nabla_h(\cdot)\times e_z/k$, reversing the last two rows. The two-dimensional inverse transform leaves a factor $1/(2\pi)$. For example, $M_{NE}=1$ gives $M_{LL}=\sin2\theta_k$ and $M_{T_hL}=\cos2\theta_k$. With $i^2$, rows 4 and 6 become $k,-k$.

#### Source matrix

Columns `ex ss ds cl fz fh` denote a unit isotropic moment, $M_{NE}=1$, $M_{ND}=1$, the diagonal $(-1/2,-1/2,1)$, a downward force and a northward force. Put $b=\mu_s/\xi_s$ and include both entries of each symmetric off-diagonal pair.

$$
2\pi F(k)=\begin{bmatrix}-1/\xi_s&0&0&-1/\xi_s&0&0\\0&0&0&0&1&0\\0&0&-1/\mu_s&0&0&0\\-2kb&k&0&k(3-4b)/2&0&1\\0&0&-1/\mu_s&0&0&0\\0&-k&0&0&0&1\end{bmatrix}.\tag{20}
$$

The code forms `F = sfct0 + k * sfct1`. The six orders are $m=(0,2,1,0,0,1)$ with angular signs $c=(1,-1,1,1,1,1)$. The integral must include the factor $1/(2\pi)$ only once.

### 6A  Source singularities and angular integral

Put $\delta_s=\delta(z-z_s)$ and place the source at the horizontal origin. With upper-minus-lower jump $J_i=[u_i]$, the singular part of the depth derivative is $-J_i\delta_s$. Transform the symmetric moment source horizontally and denote the singular stress coefficient by $C_{ij}$.

$$
\begin{aligned}\tilde b_i&=(F_i-ikM_{iL})\delta_s-M_{iz}\delta_s',\\ \sigma_{ij}&=\sigma_{ij}^{\rm reg}+C_{ij}\delta_s,\\ C_{ij}&=-\lambda_s J_z\delta_{ij}-\mu_s(J_i\delta_{jz}+J_j\delta_{iz}).\end{aligned}\tag{20a}
$$

Insert (20a) into frequency-domain balance including the body force. Inertia has no singular derivative. Differentiating regular stress contributes $-[\sigma_{iz}^{\rm reg}]\delta_s$. Equate the two singular coefficients separately.

$$
\delta_s'\!:\ C_{iz}=M_{iz},\qquad \delta_s\!:\ [\sigma_{iz}^{\rm reg}]=F_i-ikM_{iL}+ik C_{iL}.\tag{20b}
$$

Thus $J_z=-M_{zz}/\xi_s$ and $J_h=-M_{hz}/\mu_s$. Use $C_{zL}=M_{Lz}$, $C_{LL}=\lambda_sM_{zz}/\xi_s$ and $C_{T_hL}=0$, then divide horizontal components by $i$ to recover (19).

#### From plane waves to cylindrical harmonics

Let $H_m$ denote cosine or sine of order $m$. Expand the plane wave in angular Fourier modes. Orthogonality selects orders $\pm m$, combined using $J_{-m}=(-1)^mJ_m$. Count order zero once.

$$
\begin{aligned}e^{ix\cos\beta}&=\sum_{\ell=-\infty}^{\infty} i^\ell J_\ell(x)e^{i\ell\beta},\\ \frac1{2\pi}\int_0^{2\pi} H_m(\varphi)e^{ikr\cos(\varphi-\theta)}\,d\varphi&=i^mJ_m(kr)H_m(\theta).\end{aligned}\tag{20c}
$$

For $M_{ND}=1$, $(M_{Lz},M_{T_hz})=(\cos\varphi,-\sin\varphi)$. Multiply rows 3 and 5 of (19) by $i^1$, then reverse the SH sign for the basis of Section 10. Both entries are $-1/\mu_s$. The remaining $1/(2\pi)$ in (1h) gives column three of (20).

(qseis-depths)=

### 7  One source match and a reverse sweep

The upper and lower boundaries supply $H_s^U,H_s^L$ and $t_s^U,t_s^L$ at source node $s$. Unknown coefficients are $B_U,B_L\in\mathbb C^{2\times6}$ and $b_U,b_L\in\mathbb C^{1\times6}$. Set the difference of the limiting states equal to the jumps of Section 6 and solve for six right-hand sides together.

$$
\begin{aligned}{}[H_s^U\ \ -H_s^L]\begin{bmatrix} B_U\\B_L\end{bmatrix}&=F_{1:4,:},\\{}[t_s^U\ \ -t_s^L]\begin{bmatrix} b_U\\b_L\end{bmatrix}&=F_{5:6,:}.\end{aligned}\tag{21}
$$

The minus signs come solely from the jump definition. Use positive $B_L,b_L$ when recovering the lower field. The two solves have orders four and two. The latter can be omitted if SH is unnecessary.

#### Why the reverse products work

Write $\mathcal P_\ell$ for physical propagation. Since $H_{\ell+d}=\mathcal P_\ell H_\ell T_\ell$, coefficients $x_{\ell+d}$ at the next node require coefficients $T_\ell x_{\ell+d}$ here. This removes the need to invert a physical propagator. Sweep outward on each side, with $d$ still pointing toward the source.

$$
\Pi_s=I_2,\quad \gamma_s=1,\qquad \Pi_\ell=T_\ell\Pi_{\ell+d},\quad \gamma_\ell=g_\ell\gamma_{\ell+d}.\tag{22}
$$

$$
Y_{\ell,1:4}=H_\ell\Pi_\ell B_\alpha,\qquad Y_{\ell,5:6}=t_\ell\gamma_\ell b_\alpha,\qquad \alpha=\begin{cases}U&\ell\le s,\\ L&\ell>s.\end{cases}\tag{23}
$$

At a receiver, `qsmulti.f` saves `pbase` $=H_\ell T_\ell$ and `tbase` $=t_\ell g_\ell$. Multiply these by the adjacent products $\Pi_{\ell+d}$ and $\gamma_{\ell+d}$. The first step is already included for a receiver next to the source. At equal depth use the upper basis directly.

#### Index check by hand

For source node 4 and receivers at 1, 3, 4 and 6, the four recovered P–SV bases before right multiplication by the source coefficients are

$$
H_1T_1T_2T_3,\qquad H_3T_3,\qquad H_4^U,\qquad H_6T_6T_5.\tag{24}
$$

Nodes 1 and 3 share $T_3$. Results are gathered in input order. Swapping factors, applying the first step twice or negating the lower branch again produces incorrect waveforms.

#### From shared coefficients to stress at each depth

Fix $(f,k)$ in one batch and take column $b$ of a source basis. Let $y_{\ell b}$ denote the P–SV part of (23) on a solid segment of one branch. Propagating one step toward the source and using (22) gives

$$
\mathcal P_\ell y_{\ell b}
 =\mathcal P_\ell H_\ell T_\ell\Pi_{\ell+d}B_{\alpha,b}
 =H_{\ell+d}\Pi_{\ell+d}B_{\alpha,b}
 =y_{\ell+d,b}.
$$

Thus the states recovered outward from the source satisfy the original propagation equation. Let $V_{\ell b}$ and $Z_{\ell b}$ be the horizontal displacement coefficient and vertical traction in this state. Substituting $U'=(Z+\lambda_\ell k V)/\xi_\ell$ into the dilatation $U'-kV$ gives two kernels used in (34),

$$
\Theta_{\ell b}=\frac{Z_{\ell b}-2\mu_\ell kV_{\ell b}}{\xi_\ell},
\qquad \widehat{\sigma}_{zz,\ell b}=Z_{\ell b},
\qquad \xi_\ell=\lambda_\ell+2\mu_\ell .
$$

These are the real elastic parameters used by `qswvint.f` at the receiver. Even with common source coefficients, the recovered state, local material and distance weight $J_m(k r_{\ell i})$ can vary with depth. Grids or memory limits that split a calculation into batches require a separate match in each batch.

(qseis-integration)=
## Wavenumber integration and observable fields

### 8  Time-window truncation and the common grid

Trace $i$ at depth $j$ starts at $t_{0,ji}=t_{\rm start}+r_{ji}/v_{\rm red}$. Drop the second term without reduction. For each depth `qscut` estimates which deep P paths can arrive in the window. This numerical rule selects the model for propagation. Python stores separate P and S arrival tables for waveform processing.

#### Screening ray paths

Horizontal slowness $p_h=\sin i/v$ is conserved along a ray. Let $h_l,v_l$ be thickness and speed and $u_l=\sqrt{v_l^{-2}-p_h^2}$ vertical slowness. The horizontal projection $h_l\tan i$ and travel time $h_l/(v_l\cos i)$ yield

$$
x(p_h)=\sum_l n_l h_l p_h/u_l,\qquad t(p_h)=\sum_l n_l h_l/(v_l^2 u_l).\tag{25}
$$

Use $n_l=1$ between source and receiver, $n_l=2$ from the deeper endpoint to the trial reflector and zero elsewhere. The code samples $2n_r+10$ slowness increments and interpolates linearly in distance. Equal-depth direct rays use $r/v_P$. For a faster underlying layer include the head wave with critical slowness $p_c=1/v_{\rm fast}$.

$$
t_{\rm head}(r)=t(p_c)+p_c[r-x(p_c)],\qquad r\ge x(p_c).\tag{26}
$$

Keep the deepest candidate satisfying $\min_i(t_i-t_{0,ji})<T$. Denote the retained layer count by $N_j$, the summed profile thickness by $H_j$ and the wavenumber sampling factor by $s_k$. First establish the span for each receiver.

$$
L_j=\max\{\max(1,s_k)r_{j,\max},3H_j\},\qquad \Delta k_j=\pi/L_j,\qquad k_n=n\Delta k_j,\quad n\ge1.\tag{27}
$$

#### Which profiles share propagation

For ordinary km inputs, `MULTI` takes $N_*=\max_jN_j,\ L_*=\max_jL_j$, hence $\Delta k_*=\min_j\Delta k_j$. `GROUPED` requires equal layer counts and spans within $10^{-12}$ of the first span in relative terms. Distances can differ. Angular input retains individual grids.

A finer common grid still changes truncation and quadrature nodes, so equality with earlier traces is not guaranteed. Smaller Python batches choose new common grids. Internal Fortran memory splitting occurs after the common grid is chosen.

### 9  Cutoffs, smoothing and wavenumber differences

Let $h_j=|z_j-z_s|$ and $d_{ji}^2=h_j^2+r_{ji}^2$. The source radius ratio $a_0$ sets Gaussian smoothing for each distance, depth and frequency. Use the computational source-layer speed $v_{P,s}$ and the frequency increment of Section 11.

$$
a_d=a_0\min\{d_{ji},v_{P,s}/(f+\Delta f)\},\qquad G(k)=\exp[-(ka_d)^2/2].\tag{28}
$$

#### Automatic search and explicit slowness window

Without a valid slowness window, `estimate_limits` uses the first distance and displacement spectra of the four moment bases. Each receiver tracks its own running peak starting from the first wavenumber.

$$
A_j(k)=kG(k)\left(\sum_{b=1}^4\sum_{l\in\{1,3,5\}}|Y_{lb}(z_j;k)|^2\right)^{1/2}.\tag{29}
$$

Stop when the indicator reaches the running peak times `eps_estimate_wavenumber` or zero. Pass one uses radius $a_0d_{j1}$. Pass two starts at its endpoint and limits the radius using $f_N$. Both probes retain the zero-frequency complex material parameters. The limiting indices are 10000 and 45000. Interpolate between the resulting endpoints $K_0,K_N$.

$$
\begin{aligned}\mathbf c(f)&=\mathbf c_0+(\mathbf c_N-\mathbf c_0)\sqrt{f^2+(\pi f_i)^2}/f_N,\\ \mathbf c_b&=(0,0,0.8K_b,K_b),\qquad b\in\{0,N\}.\end{aligned}\tag{30}
$$

For explicit slowness corners use $\mathbf c_0=0,\ \mathbf c_N=2\pi f_N\mathbf p$, convert s/km to s/m and omit DC. The taper is 1 on $[c_2,c_3]$. On either shoulder use $\cos(\pi x/2)$, where $x$ runs from 0 at the plateau to 1 at the outer edge. The weight is zero outside.

Let $p_d$ be the difference order. Put $N_k=2+\lfloor c_{N,4}^{\max}/\Delta k\rfloor+p_d$ using the batch maximum. For each depth, $c_{N,4}$ denotes its own high-frequency outer corner.

$$
\begin{aligned}u&=\min(2+\lfloor c_4(f)/\Delta k\rfloor,N_k-p_d,2+\lfloor c_{N,4}/\Delta k\rfloor),\\l&=\min(1+\lfloor c_1(f)/\Delta k\rfloor,u)+p_d,\qquad l\le n\le u.\end{aligned}\tag{31}
$$

#### Origin of the difference transform

The Bessel equation gives $\mathcal D_\nu J_\nu(kr)=d_{ji}^2J_\nu(kr)$. Integration by parts with weight $k\,dk$ makes the operator self-adjoint when boundary terms vanish, giving

$$
\begin{aligned}\mathcal D_\nu&=h_j^2+\nu^2/k^2-k^{-1}\partial_k-\partial_k^2,\\ \int aJ_\nu k\,dk&=d_{ji}^{-2p_d}\int(\mathcal D_\nu^{p_d}a)J_\nu k\,dk.\end{aligned}\tag{32}
$$

The implementation applies centred differences to the smoothed spectrum, using one extra point on either side per pass, then applies the taper. The order $p_d$ is `ndtrans`, default 0. Check finite-window and differencing errors by varying the sampling.

(qseis-stress)=

### 10  Recovering all 19 components

For angular sign $c=1$ take $(F,G)=(\cos m\theta,\sin m\theta)$ and swap them for $c=-1$. Then $\partial_\theta F=-cmG$ and $\partial_\theta G=cmF$. Expand the horizontal field as $V\nabla_h(J_m F)/k+W\nabla_h(J_m G)\times e_z/k$. The identities below convert radial and angular derivatives into adjacent orders.

$$
2J_m'(x)=J_{m-1}(x)-J_{m+1}(x),\qquad 2mJ_m(x)/x=J_{m-1}(x)+J_{m+1}(x).\tag{33}
$$

At a receiver `qswvint.f` uses real $\mu_r=\rho v_S^2$, $\lambda_r=\rho v_P^2-2\mu_r$ and $\xi_r=\lambda_r+2\mu_r$. Eliminating $U'$ from $Z=\xi_r U'-\lambda_r kV$ gives the volumetric kernel. Define nine kernels and orders.

$$
\begin{aligned}a_{1:5}&=(U,(V+cW)/2,(V-cW)/2,(Z-2\mu_r kV)/\xi_r,Z),\\a_{6:9}&=((X+cS)/2,(X-cS)/2,kV,kW),\\ \nu&=(m,m-1,m+1,m,m,m-1,m+1,m,m).\end{aligned}\tag{34}
$$

Use $G_k$ for Gaussian smoothing and $w_k$ for the taper of Section 9. All expressions below are per-wavenumber contributions. Sum over $k$ at the end. Put $x=kr$ and $d^2=h_j^2+r^2$.

$$
\begin{aligned}y_l&=k\Delta k\,w_k\,\mathcal D_{\nu_l}^{p_d}(a_l G_k),\qquad B_l=y_l J_{\nu_l}(x)/d^{2p_d},\\ (B_{10},B_{11})&=y_1(J_{m-1},J_{m+1})/d^{2p_d}.\end{aligned}\tag{35}
$$

From $\varepsilon_{\theta\theta}=(u_r+\partial_\theta u_\theta)/r$, $\varepsilon_{r\theta}=\omega_z+(\partial_\theta u_r-u_\theta)/r$ and $\boldsymbol\omega=\nabla\times u/2$, for $r>0$ obtain

$$
\begin{aligned}A_r&=[(m-1)B_2+(m+1)B_3]/r,\\ C_r&=c[(m-1)B_2-(m+1)B_3]/r,\\ (u_z,u_r,u_\theta,\Theta)&=(B_1,B_2-B_3,-c(B_2+B_3),B_4),\\ (\sigma_{zz},\sigma_{zr},\sigma_{z\theta})&=(B_5,B_6-B_7,-c(B_6+B_7)),\\ (\varepsilon_{zz},\varepsilon_{zr},\varepsilon_{z\theta})&=(B_5-\lambda_r B_4,\sigma_{zr},\sigma_{z\theta})/(2\mu_r),\\ (\varepsilon_{\theta\theta},\varepsilon_{rr},\varepsilon_{r\theta})&=(-A_r,-B_8+A_r,B_9/2-C_r),\\ \sigma_{ab}&=\lambda_r\Theta\delta_{ab}+2\mu_r\varepsilon_{ab},\qquad a,b\in\{r,\theta\},\\ \omega_z&=B_9/2,\\ \omega_r&=-ck(B_{10}+B_{11})/2-\varepsilon_{z\theta},\\ \omega_\theta&=-k(B_{10}-B_{11})/2+\varepsilon_{zr}.\end{aligned}\tag{36}
$$

Here $\Theta=\operatorname{tr}\varepsilon$. Shears are tensor strains. [Section 10B](#qseis-axis) covers the axial branch.

### 10A  Cylindrical strain and rotation

Consider one wavenumber at $r>0$ with no differencing. Write $J=J_m(x)$ with $x=kr$. On this page a dot on $J$ denotes differentiation in $x$. The angular factors $F,G$ are those in Section 10. Differentiate the two horizontal potentials and take the indicated cross product.

$$
\begin{aligned}u_r&=(V\dot J+cmWJ/x)F,& u_\theta&=(-cmVJ/x-W\dot J)G,\\ u_z&=UJF,& \Theta&=(U'-kV)JF.\end{aligned}\tag{36a}
$$

Use (33) and put $b_\pm=(V\pm cW)J_{m\mp1}/2$. Then $u_r=(b_+-b_-)F$ and $u_\theta=-c(b_++b_-)G$. Replacing $V,W$ by $X,S$ gives the corresponding shear tractions.

#### The polar basis rotates with azimuth

Since $\partial_\theta e_r=e_\theta$ and $\partial_\theta e_\theta=-e_r$, an azimuthal derivative also differentiates the basis. The two geometric contributions become

$$
\begin{aligned}\frac{u_r+\partial_\theta u_\theta}{r}&=-\frac{(m-1)b_++(m+1)b_-}{r}F,\\ \frac{\partial_\theta u_r-u_\theta}{r}&=-c\frac{(m-1)b_+-(m+1)b_-}{r}G.\end{aligned}\tag{36b}
$$

The first term is $\varepsilon_{\theta\theta}$. Subtract it from the horizontal divergence $-kVJF$ to get $\varepsilon_{rr}$. Split the gradient into symmetric and antisymmetric parts to obtain

$$
\begin{aligned}2\omega_z&=\partial_r u_\theta-(\partial_\theta u_r-u_\theta)/r=kWJG,\\ \varepsilon_{r\theta}&=\omega_z+(\partial_\theta u_r-u_\theta)/r,\\ \omega_r&=r^{-1}\partial_\theta u_z-\varepsilon_{z\theta},\qquad \omega_\theta=\varepsilon_{zr}-\partial_r u_z.\end{aligned}\tag{36c}
$$

The last equality in the first row uses Bessel’s equation. Equation (33) gives the adjacent orders for the two horizontal derivatives of $u_z$. Weight each kernel as in (34)–(35) and extract the coefficients of $F,G$ to obtain (36). Higher-order differences act on individual kernels. [Section 10B](#qseis-axis) gives the axial limit.

(qseis-axis)=

### 10B  Axis, interfaces and fluids

At $r=0$ the physical receiver must differ in depth from the source. Use computational depths, flattened if enabled. Normally $z_j$ is the receiver depth. With a separate receiver model, $z_j$ is the depth of its base, the matching plane in the main model. For one axial trace, `qscut` uses the vertical direct P time $T_P=\sum_\ell h_\ell/v_{P,\ell}$ from $z_s$ to $z_j$. Set $d=|z_j-z_s|$. If the matching plane is at source depth ($d=0$), only $p_d=0$ is valid.

Use $g_0=1$ for $p_d=0$ and $g_0=d^{-2p_d}$ for $p_d>0$ and $d>0$. Take the limit of (36) using $J_0(0)=1$, $J_{-1}(x)=-J_1(x)\sim-x/2$ and $J_2(x)\sim x^2/8$. With $y_l$ from (35), set $D_0=k(y_2+y_3)/2$ and $D_2=ky_2/2$. The horizontal components from `qswvint.f` are

$$
\begin{aligned}(\varepsilon_{\theta\theta},\varepsilon_{rr},\varepsilon_{r\theta})&=g_0\begin{cases}(-D_0,-y_8+D_0,0)&m=0,\\(0,0,0)&m=1,\\(-D_2,D_2,-cD_2)&m=2,\end{cases}\\(\sigma_{\theta\theta},\sigma_{rr},\sigma_{r\theta})&=\lambda_r B_4(1,1,0)+2\mu_r(\varepsilon_{\theta\theta},\varepsilon_{rr},\varepsilon_{r\theta}).\end{aligned}\tag{47}
$$

For $m=0$, $y_2=y_3$ and $y_9=0$, so the shear vanishes. On the axis $B_4=\Theta=g_0 y_4 J_m(0)$, which vanishes for $m=1,2$. Apply $g_0$ once per term. Check continuity at small positive offsets with the same difference order. To assess integration accuracy, refine the wavenumber grid and compare with $p_d=0$. The source plane uses the upper solution. A material node exactly at an interface uses the lower material index. Evaluate nearby points on both sides for interface stresses.

An input $v_S\le0.05v_P$ is replaced by $0.045v_P$ and a fluid mask is set. The dynamic basis projects the reverse SV row and associated coupling terms, with a separate receiver projection. SH stepping still occurs. Check the marine motion mask and the suitability of this approximation.

If an earlier solver omitted $g_0$ for $p_d>0$, rebuild groups containing the axis before using horizontal strain or stress. The volumetric term already includes this factor, so rescaling the whole stress tensor cannot recover the result.

### 11  From complex spectra to time series

Python sets $n_t=\operatorname{round}(T/\Delta t_{\rm req}+1)$ using the requested interval. Fortran includes both endpoints, giving the native interval below. Internally the FFT is padded to a power of two.

$$
\Delta t=T/(n_t-1),\quad N=2^{\lceil\log_2 n_t\rceil}=2n_f,\quad\Delta f=1/(N\Delta t),\quad f_N=n_f\Delta f.\tag{37}
$$

#### Source time function

The built-in unit-area pulse is $w(t)=2\sin^2(\pi t/\tau)/\tau$ on $[0,\tau]$. The input `wavelet_duration` gives $\tau/\Delta t$ and defaults to 2 if nonpositive. Integrate $2\sin^2x=1-\cos2x$ term by term with $x=f\tau$ to obtain

$$
W(f)=\int_0^\tau w(t)e^{-i2\pi ft}dt=\frac{i(e^{-i2\pi x}-1)}{2\pi x(1-x^2)},\quad W(0)=1,\quad W(1/\tau)=-1/2.\tag{38}
$$

Near $|x-1|\le10^{-4}$ the code uses $-1/[x(1+x)]$. Type 0 takes a custom moment-rate function. Insert the count $2\le n_w\le1024$ and the samples after the duration and type record. Spacing is $h=\tau/(n_w-1)$. The code integrates a piecewise linear interpolant, with trapezoidal area at DC and no automatic normalization.

$$
W_0(f)=\sum_{n=0}^{n_w-2}e^{-i2\pi fnh}\int_0^h\left[w_n+(w_{n+1}-w_n)t/h\right]e^{-i2\pi ft}\,dt.\tag{39}
$$

#### Time reduction and inversion

Let $s=i\Omega$ and $K_l$ be the integrated spectrum after flattening corrections. The instrument factor is $H(s)=A\prod(s-z_a)/\prod(s-p_b)$ with default 1. The code multiplies the gain only if $|A|\ne1$. For $f_l=l\Delta f$ apply the time shift, response and source spectrum.

$$
\begin{aligned}C_l&=K_l e^{s_l t_{0,ji}}H(s_l)W(f_l),\qquad 0\le l<n_f,\\ x_n&=\Delta f\,e^{-2\pi f_i n\Delta t}\operatorname{Re}\sum_{l=0}^{N-1}C_l e^{i2\pi ln/N}.\end{aligned}\tag{40}
$$

Fill $C_{N-l}=\overline{C_l}$ for $1\le l<n_f$ and set $C_{n_f}=0$. Write only $n_t$ samples. Types 0 and 1 give rates. For type 2 Fortran returns $\Delta t\sum_{u=0}^n x_u$. The ASCII time column is $t_{\rm start}+n\Delta t$. Physical time also includes each trace’s $r/v_{\rm red}$ when enabled.

The solver uses double precision internally. Text output rounds times, waveforms and the layer table to float32 and writes nine significant digits (ES17.8E3). Read whitespace-separated columns as float32. At large offsets two adjacent times can round to the same value. In that case reconstruct the grid from the input and sample index.

(qseis-rotation)=

### 12  Source synthesis and component order

Subscripts $N,E,D$ denote north, east and down. Fortran mode 1 accepts `NN EE DD NE ED ND`. A Python six-entry `focal_mechanism` uses `NN NE ND EE ED DD`. Both use N·m. Copying six entries without reordering them changes the source.

For Fortran mode 2 let $a$ point along strike, $b$ down dip and $\psi$ be rake. Put $u=a\cos\psi-b\sin\psi$ and $n=a\times b$. The source rotation and tensor are

$$
\begin{aligned}R_s&=[(u-n)/\sqrt 2,\ a\sin\psi+b\cos\psi,\ (u+n)/\sqrt 2],\\M&=R_s\,\operatorname{diag}(I-C/2+D,I-C/2,I+C-D)\,R_s^{\mathsf T}.\end{aligned}\tag{41}
$$

$I,C,D$ are the isotropic, CLVD and double-couple inputs. Strike $\phi$ and dip $\delta$ give $a=(\cos\phi,\sin\phi,0)$ and $b=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta)$.

#### Azimuthal weights

Let $\alpha$ be source-to-receiver azimuth, $I=\operatorname{tr}M/3$ and $D_2=(M_{NN}-M_{EE})/2$. Project onto $e_r=(\cos\alpha,\sin\alpha,0)$ and $e_\theta=(-\sin\alpha,\cos\alpha,0)$ to form $M_{rr},M_{r\theta},M_{rD},M_{\theta D}$. Substitution in the source bases of Section 6 gives two sets of weights.

$$
\begin{aligned}w_{\rm ex}&=I,\qquad w_{\rm cl}=M_{DD}-I,\\ w_{\rm ss}&=M_{NE}\sin2\alpha+D_2\cos2\alpha,\\ w_{\rm ds}&=M_{ND}\cos\alpha+M_{ED}\sin\alpha,\\ w_{\rm ss}^{T}&=M_{NE}\cos2\alpha-D_2\sin2\alpha,\\ w_{\rm ds}^{T}&=M_{ND}\sin\alpha-M_{ED}\cos\alpha.\end{aligned}\tag{42}
$$

For `tt ezt ert szt srt oz or` use $w_{\rm ss}^T G_{\rm ss}+w_{\rm ds}^T G_{\rm ds}$. All other components use the dot product with the four ordinary weights. Fortran force mode 3 uses $G_{\rm fh}(F_N\sin\alpha-F_E\cos\alpha)$ for the first group and $G_{\rm fz}F_D+G_{\rm fh}(F_N\cos\alpha+F_E\sin\alpha)$ otherwise. The Python reader synthesizes moment sources only.

#### Rotation to east, north, up

Using native $(r,\theta,z)$ as columns, transform a vector and a symmetric tensor by

$$
Q=\begin{bmatrix}\sin\alpha&\cos\alpha&0\\\cos\alpha&-\sin\alpha&0\\0&0&-1\end{bmatrix},\quad v_{\rm ENU}=Qv,\quad A_{\rm ENU}=QAQ^{\mathsf T}.\tag{43}
$$

With `rotate=True`, vectors return `E N U` and tensors `EE EN EU NN NU UU`. With `rotate=False`, motion and rotation return $(v_r,-v_\theta,-v_z)$, while tensors return $(A_{\theta\theta},A_{r\theta},-A_{z\theta},A_{rr},-A_{zr},A_{zz})$. At zero azimuth the radial direction points north, the native transverse direction east, and downward motion becomes negative up.

(qseis-finite)=
## Finite sources and rupture timing

### 13  Source windows and fault geometry

A horizontal footprint represents a layer of simultaneous, identically oriented point sources. A dipping rupture requires source depths, distances, azimuths and onset times for individual fault cells. The two operations can also be combined. In that case the footprint smooths every cell independently.

#### Horizontal Fourier transform

Let $P(\boldsymbol\xi)$ integrate to one on the horizontal plane. Horizontal translation invariance gives a convolution for any output $u$ of the point kernel $G$ in fixed Cartesian axes. Translating the Fourier integral by $\mathbf y=\mathbf x-\boldsymbol\xi$ separates the source factor.

$$
u(\mathbf x)=\int_{\mathbb R^2} G(\mathbf x-\boldsymbol\xi)P(\boldsymbol\xi)\,d^2\xi,\qquad
\widehat u(\mathbf k)=\widehat G(\mathbf k)
\int_{\mathbb R^2}e^{-i\mathbf k\cdot\boldsymbol\xi}P(\boldsymbol\xi)\,d^2\xi .
$$

For a radial distribution, write $k=|\mathbf k|$, $r=|\boldsymbol\xi|$. The angular integral of $\exp(-ikr\cos\theta)$ is $2\pi J_0(kr)$, so each azimuthal order acquires the same scalar multiplier.

$$
H(k)=2\pi\int_0^\infty P(r)J_0(kr)\,r\,dr,\qquad H(0)=1 .
$$

A point gives $H=1$. For a uniform disk of radius $a$, put $x=kr$ and use $(xJ_1(x))'=xJ_0(x)$.

$$
P_D(r)=\frac{\mathbf{1}_{r\le a}}{\pi a^2},\qquad
H_D(k)=\frac{2}{(ka)^2}\int_0^{ka}xJ_0(x)\,dx
=\frac{2J_1(ka)}{ka}
=1-\frac{(ka)^2}{8}+\frac{(ka)^4}{192}+O((ka)^6).
$$

A Gaussian with standard deviation $\sigma$ on each horizontal axis separates into two normalized one-dimensional densities. Completing the square in each Fourier integral gives

$$
P_G(r)=\frac{e^{-r^2/(2\sigma^2)}}{2\pi\sigma^2},\qquad
H_G(k)=\prod_{j=1}^2 e^{-\sigma^2 k_j^2/2}=e^{-\sigma^2 k^2/2}.
$$

This normalization conserves the total source moment or force. In `qswvint.f` the signed factor multiplies the kernels before wavenumber differencing. The automatic cutoff uses the Gaussian width or the unwindowed spectrum for a disk, because internal zeros of $J_1$ do not bound its tail.

#### Dipping rectangular patches

In north, east, down coordinates, let strike $\phi$ be clockwise from north, dip $\delta$ positive to the right of strike and rake $\lambda_r$ positive up dip. The unit vectors along strike, down dip, normal to the fault and parallel to slip are

$$
\begin{aligned}
\mathbf t&=(\cos\phi,\sin\phi,0),\\
\mathbf d&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf d\times\mathbf t,\qquad
\mathbf b=\cos\lambda_r\,\mathbf t-\sin\lambda_r\,\mathbf d .
\end{aligned}
$$

A tangential slip $D\mathbf b$ across a surface has moment density $C_{ijkl}D b_k n_l$. Contracting the isotropic stiffness tensor removes its volumetric term because $\mathbf b\cdot\mathbf n=0$. Hence, for a patch of length $L$, width $W$ and uniform scalar moment density,

$$
M_0=\int_A \mu D\,dA,\qquad
\mathcal M_{ij}=\frac{M_0}{LW}(b_i n_j+n_i b_j).
$$

Use SI units for this relation. The input supplies total $M_0$ per row. For a uniform slip cutting across layers with different rigidity, split the fault and assign each patch its own moment. Let $\mathbf x_0$ be the start of the upper edge and let $K_{ij}$ map a unit moment to the desired observable in a common frame. For a shared source spectrum $S(s)$ the exact contribution reads

$$
\begin{aligned}
\mathbf x(a,b)&=\mathbf x_0+a\mathbf t+b\mathbf d,\qquad s=2\pi(-f_i+i f),\\
U(s)&=S(s)\int_0^L\!\int_0^W
 K_{ij}(\mathbf x_R,\mathbf x(a,b),s)\mathcal M_{ij}\,
 e^{-s\tau(a,b)}\,db\,da .
\end{aligned}
$$

The delay factor follows from the substitution $t'=t-\tau$ on the damped Fourier contour. For $V_r>0$ the rupture propagates radially in the plane from $(a_h,b_h)$. For $V_r=0$ use $\tau=t_0$. Midpoint quadrature with $N_x$ by $N_y$ cells gives

$$
\begin{aligned}
a_p&=(p-\tfrac12)L/N_x,\quad b_q=(q-\tfrac12)W/N_y,\\
\tau_{pq}&=t_0+\sqrt{(a_p-a_h)^2+(b_q-b_h)^2}/V_r\quad(V_r>0),\\
M^{pq}_{ij}&=\frac{M_0}{N_xN_y}(b_i n_j+n_i b_j),\\
U(s)&\simeq S(s)\sum_{p=1}^{N_x}\sum_{q=1}^{N_y}
K_{ij}(\mathbf x_R,\mathbf x(a_p,b_q),s)M^{pq}_{ij}e^{-s\tau_{pq}}.
\end{aligned}
$$

The quadrature error is second order in each cell spacing for a twice continuously differentiable integrand. At rupture initiation, interfaces or nearby receivers, refine both directions until the quantity of interest stabilizes. Use a time window covering the latest rupture and wave arrivals.

Each cell has its own receiver distance and azimuth $\alpha$. The reference station position is $(r_0\cos\alpha_0,r_0\sin\alpha_0,z_R)$. Subtract the cell coordinates to obtain the horizontal offset and compute $\alpha$ with the two-argument arctangent. In $(z,r,t)$ order, with $\beta=\alpha-\alpha_0$, use

$$
Q=\begin{pmatrix}1&0&0\\0&\cos\beta&-\sin\beta\\0&\sin\beta&\cos\beta\end{pmatrix},\qquad
\mathbf v_0=Q\mathbf v,\quad T_0=QTQ^{\mathsf{T}}.
$$

Motion and rotation use the vector rule, strain and stress the tensor rule. Volumetric strain is unchanged. At zero horizontal offset use the reference azimuth. `qsfault.f` recomputes the propagation model and integration grid for each cell, applies the moment weights of Section 12, rotates and sums complex spectra, then calls `qsfftinv` once per selected component and depth. This applies the common wavelet and instrument response once.

(qseis-code)=
## Equations, routines and references

### Model and propagation

The following routines appear in execution order. Fortran files are under `SourceCode` in the standalone repository and `fortran_src_codes/qseis2027_src` in the package. Unless specified, append `.f` to the routine name.

#### Building the grid for one receiver batch

`qsmain.f` calls `qsgetinp`. The helper `getdata` skips comments. `qsglobal.h` declares common grids, layer parameters and switches. Equation (37) sets `dt, nf, df`. Equation (41) maps a mechanism to the north, east, down tensor before component selection.

`qsgetinp` applies (2), then `qssublay` subdivides layers via (4). `qslayer` sorts and merges layer tops, source and receiver nodes. `nno` maps each node to a material layer. `ls` and `izrec` locate source and receivers. In `qsgetinp.f`, `qscut` uses (25)–(27) to select the model and grid span. `qsfilters` selects allowed wave types.

`qsmain.f` groups `nbase` and `gridlen` values. `idx` retains request order. `qssource` has populated `sfct0` and `sfct1` for the six columns of (19)–(20). The analytical layer solutions below implement (1a)–(1h) and (6)–(9) in the spectral domain.

#### Boundary problem for each frequency and wavenumber

`qswvint` calls `qsqmodel` for `cla, cmu, acc`, the $\lambda,\mu,a$ of (5)–(6). Its internal `kernel` calls `qskern` for a single depth, using `qspsv` and, when needed, `qssh`. Multiple depths use `qsmulti`. Both paths call `qswaveno` for `kp, ks, wa, wb` in (9d)–(10).

`qsve2am` and `qsam2ve` convert between states and modes in (11)–(13). Near the static limit `qsmatrix0` uses (14)–(15) to avoid cancellation. `qsmulti` forms `orth` and `step` via (16)–(17). `qshksh` forms the scaled SH step in (18).

`cdgemp` solves the six right-hand sides in (21) together. The reverse products of `step, decay` act on `pbase, tbase` in `qsmulti` via (22)–(24). The result is indexed by state row, basis source and batch depth.

### Integration and output

#### From six state rows to waveforms

In `qswvint.f`, `estimate_limits` determines each depth’s wavenumber range via (28)–(31). `cache_bessel` calls `qsbsj` to cache orders $J_{-1}$ through $J_3$. Higher indices are evaluated on demand. Blocks hold 512 wavenumbers plus the overlap required by differencing.

The internal `integrate` routine puts the nine kernels of (34) in `y0`. It applies Gaussian smoothing per distance, differences via (32), then `taper` and $k\Delta k$. The array `yb` holds $B_l$ from (35). The array `g` accumulates the 19 channels of (36) in `accum`. Only pairs selected by `ich` reach `bank`. Equation (3) applies after integration.

`qsfftinv` reads a frequency-by-distance slice of `bank`. `qswavelet` evaluates (38)–(39). `four1` computes the positive-exponent sum of (40). `qsfftinv` removes damping and integrates rates when required. `qsputtime` writes the time column for the requested sample count.

For an extra mechanism, `qsmultis` applies (42) one component at a time. In replay mode successive real samples occupy the real and imaginary parts of a complex slot. For odd length the last sample uses only the real part. Replay operates on time-domain files. Equation (45) gives workspace sizes.

#### Tracing an output back to its kernel

`create_qseis2027_bulk.py` schedules jobs. `create_qseis2027.py` selects the solver. `read_qseis2027.py` reads and synthesizes traces. Use {ref}`(44) <qseis-storage>` to locate a binary record and (43) to rotate both tensor indices.

For vertical normal stress, (7) defines $Z$ and (23) restores state row 2. Equations (34)–(35) turn it into $B_5$. `integrate` adds it to slot 11, `szz`. After inversion and lookup, combine moment bases with the ordinary weights of (42). Two vertical sign reversals give $\sigma_{UU}=\sigma_{zz}$ in ENU.

### Tracing equations into the implementation

**Model and window.** `qsgetinp.f` reads the records and contains `qscut` and `qsfilters`. The files `qssublay.f` and `qslayer.f` discretize gradients and insert nodes. The driver `qsmain.f` manages batching, output indices and spectral assembly.

**Propagation.** `qsqmodel.f` and `qswaveno.f` form complex moduli and vertical wavenumbers. `qsve2am.f`, `qsam2ve.f`, `qsmatrix0.f` and `qshksh.f` implement the basis changes and steps. `qssource.f` builds jumps. The multiple and single receiver entries are `qsmulti.f` and `qskern.f`.

**Integration and synthesis.** `qswvint.f`, `qsbsj.f` and `taper.f` integrate in space. `qsmultis.f` combines sources. `qswavelet.f` and `qsfftinv.f` recover time series. `create_qseis2027_bulk.py` and `create_qseis2027.py` build libraries. `read_qseis2027.py`, `_qseis.py` and `geo.py` implement reading, timing and rotations.

### Method and version scope

For the underlying stabilization see Wang, R. (1999). A simple orthonormalization method for stable and efficient computation of Green’s functions. Bulletin of the Seismological Society of America, 89(3), 733–741. [DOI 10.1785/BSSA0890030733](https://doi.org/10.1785/BSSA0890030733).

Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534. See the [citation guide](../references.md).
