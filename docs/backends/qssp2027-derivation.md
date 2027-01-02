# QSSP2027 mathematical derivation

For each frequency and spherical harmonic degree, solve the radial equations and match the source once per receiver batch. The angular sum then gives the wavefield at each station. The degree cutoff controls the radial spectra. The difference order controls how the angular series is evaluated.

[User guide](qssp2027.md) · [Fortran source](https://github.com/Zhou-Jiangcheng/qssp2027) · [Finite-fault synthesis](finite-fault.md)

[Self-gravity](#qssp-waves) → [Radial propagation](#qssp-propagation) → [Degree cutoff](#qssp-cutoff) → [Harmonic summation](#qssp-sum) → [Synthesis](#qssp-synthesis) → [Layer gravity](#qssp-gravity) → [Code and references](#qssp-code)

(qssp-waves)=
## Wave equation in a self-gravitating Earth

### A1  From momentum balance to the self-gravitating wave equation

Let $\mathcal V(t)$ be a material volume with outward normal $\mathbf n$. Write $\varrho,\mathbf v,\boldsymbol\Sigma,\Psi$ for density, velocity, total stress positive in tension, and gravitational potential. Gravity is $+\nabla\Psi$ and $\mathbf f$ is an applied force per unit volume. Neglect rotation of the Earth and background flow.

$$
\frac{d}{dt}\int_{\mathcal V}\varrho\mathbf v\,dV=\int_{\partial\mathcal V}\boldsymbol\Sigma\mathbf n\,dS+\int_{\mathcal V}(\varrho\nabla\Psi+\mathbf f)\,dV .\tag{A1}
$$

Mass conservation converts the left side into the integral of density times material acceleration. Apply the divergence theorem to the traction integral. Since the volume is arbitrary, the local equation and Poisson equation are

$$
\varrho\frac{D\mathbf v}{Dt}=\nabla\cdot\boldsymbol\Sigma+\varrho\nabla\Psi+\mathbf f,\qquad \nabla^2\Psi=-4\pi G_N\varrho .\tag{A2}
$$

The static reference state has stress $-p_0 I$ and density $\rho(r)$. Radius increases outwards and $g>0$ is the magnitude of inward gravity. Hydrostatic balance and the radial Poisson equation give

$$
\Psi_0'=-g,\qquad p_0'=-\rho g,\qquad g'+2g/r=\gamma,\qquad\gamma=4\pi G_N\rho .\tag{A3}
$$

Let $\delta$ denote an Eulerian perturbation and $\Delta_m$ a material perturbation. The displacement is $\mathbf u$ with $u_r=\mathbf u\cdot\mathbf e_r$. The volume ratio is $1+\nabla\cdot\mathbf u$ to first order. For a field $a$ use $\Delta_m a=\delta a+\mathbf u\cdot\nabla a_0$. Hence

$$
\delta\rho=-\nabla\cdot(\rho\mathbf u),\quad \delta\boldsymbol\Sigma=\boldsymbol\tau-\rho g u_r I,\quad \boldsymbol\tau=\Delta_m\boldsymbol\Sigma .\tag{A4}
$$

Set $\phi=\delta\Psi$. Subtract static balance from (A2) and retain first-order terms. Acceleration is $\ddot{\mathbf u}$. Both density and potential gradient contribute to the change in gravitational force per unit volume.

$$
\begin{aligned}\rho\ddot{\mathbf u}&=\nabla\cdot\boldsymbol\tau-\nabla(\rho g u_r)+g\mathbf e_r\nabla\cdot(\rho\mathbf u)\\&\quad+\rho\nabla\phi+\mathbf f,\\\nabla^2\phi&=4\pi G_N\nabla\cdot(\rho\mathbf u).\end{aligned}\tag{A5}
$$

Advection of the hydrostatic pressure supplies the second term on the right. This term cancels the radial density gradient in the momentum equation and contributes to horizontal force balance in fluids.

### A2  Isotropic elasticity and harmonic projection

With the time factor $e^{\mathrm i\omega t}$, the operator $\partial_t^2$ becomes $-\omega^2$. For isotropic linear elasticity the material stress increment is determined by the strain. The moduli $\lambda,\mu$ may be complex as in (4) and (5).

$$
\boldsymbol\epsilon=\tfrac12[\nabla\mathbf u+(\nabla\mathbf u)^T],\qquad\boldsymbol\tau=\lambda(\nabla\cdot\mathbf u)I+2\mu\boldsymbol\epsilon .\tag{A6}
$$

As a check, set $g=\phi=0$ in a homogeneous source-free layer. Expand the stress divergence, then take the divergence and curl. With $d_v=\nabla\cdot\mathbf u$ and $\mathbf c=\nabla\times\mathbf u$ this gives

$$
\begin{aligned} -\rho\omega^2\mathbf u&=(\lambda+\mu)\nabla d_v+\mu\nabla^2\mathbf u,\\ (\nabla^2+\rho\omega^2/K)d_v&=0,\qquad(\nabla^2+\rho\omega^2/\mu)\mathbf c=0 .\end{aligned}\tag{A7}
$$

Here $K=\lambda+2\mu$ is the longitudinal modulus. The shear equation applies in solids. Retain the full stress divergence when properties vary. For a scalar harmonic $Y=Y_{\ell m}$ on the unit sphere set $\mathbf P=\nabla_S Y$ and $\mathbf T=\mathbf e_r\times\mathbf P$. Integration by parts on the sphere gives

$$
\begin{aligned}\nabla_S\cdot\mathbf P&=-LY,\qquad\nabla_S\cdot\mathbf T=0,\quad L=\ell(\ell+1),\\\langle\mathbf P,\mathbf T\rangle&=0,\quad\|\mathbf P\|^2=\|\mathbf T\|^2=L\|Y\|^2 .\end{aligned}\tag{A8}
$$

The tangential field splits into gradients and rotated gradients. Expand the radial field in $Y$. Radial material properties decouple the pairs $(\ell,m)$. For $\mathbf u=U Y\mathbf e_r+V\mathbf P+W\mathbf T$ and $\phi=\Phi Y$, differentiation of the local basis contributes the curvature terms proportional to $1/r$.

$$
\begin{aligned}\epsilon_{rr}&=U'Y,\quad 2\boldsymbol\epsilon_{rS}=[V'+(U-V)/r]\mathbf P+(W'-W/r)\mathbf T,\\r\boldsymbol\epsilon_{SS}&=UY I_S+V\nabla_S\nabla_S Y+W\,\operatorname{sym}\nabla_S\mathbf T .\end{aligned}\tag{A9}
$$

$I_S$ is the tangent-plane identity and $\operatorname{sym}$ takes the symmetric part. Trace (A9) and substitute into (A6) to obtain $D,E,F,G$ in (7) and (8), with $\boldsymbol\tau_{rS}=F\mathbf P+G\mathbf T$.

### A3  Radial and tangential force balance

Write $SY$ for the tangential stress trace and $H_S\mathbf P+J\mathbf T$ for its unit-sphere divergence. Commuting covariant derivatives on the unit sphere gives $\operatorname{div}_S\nabla_S\nabla_SY=(1-L)\mathbf P$. Since $\mathbf T$ is divergence-free, $2\operatorname{div}_S\operatorname{sym}\nabla_S\mathbf T=(2-L)\mathbf T$. Substitution of (A9) yields

$$
\begin{aligned}S&=2\lambda D+2\mu(2U-LV)/r,\\H_S&=\lambda D+2\mu[U+(1-L)V]/r,\qquad J=\mu(2-L)W/r .\end{aligned}\tag{A10}
$$

The area of a spherical surface element scales as $r^2$. Rotation of the local basis adds another tangential traction divided by $r$ to the tangential balance. The stress divergence therefore projects as

$$
\begin{aligned}(\nabla\cdot\boldsymbol\tau)_r&=[(r^2E)'/r^2-(S+LF)/r]Y,\\(\nabla\cdot\boldsymbol\tau)_S&=(F'+3F/r+H_S/r)\mathbf P+(G'+3G/r+J/r)\mathbf T .\end{aligned}\tag{A11}
$$

Write the hydrostatic and gravitational terms in (A5) as $\rho(b_rY\mathbf e_r+b_S\mathbf P)$. The terms in $\rho' g U$ cancel upon differentiation. Equation (A3) gives

$$
\begin{aligned}b_r&=\Phi'+gD-g'U-gU'=\Phi'+(4g/r-\gamma)U-gLV/r,\\b_S&=(\Phi-gU)/r .\end{aligned}\tag{A12}
$$

Away from the source set $\mathbf f=0$ and compare the three projections. The toroidal equation has no gravitational term and gives (10). The spheroidal tractions satisfy

$$
\begin{aligned}(r^2E)'&=r(S+LF)-\rho r^2(\omega^2U+b_r),\\(r^2F)'&=-r(F+H_S)-\rho r^2(\omega^2V+b_S).\end{aligned}\tag{A13}
$$

From (9), $KD=E+2\mu(2U-LV)/r$. With $A=\lambda/K$ and $B=\mu(1+2A)$, (A10) becomes

$$
\begin{aligned}S&=2AE+2B(2U-LV)/r,\\H_S&=AE+\{2BU-2\mu[2L(1-\mu/K)-1]V\}/r .\end{aligned}\tag{A14}
$$

Insert (A14) and $\Phi'-\gamma U=X-(\ell+1)\Phi/r$ into (A13), multiply by $r$ and use (11). These are rows two and four of (12). The product rule gives rows one and three.

### A4  Potential flux, fluid reduction and interfaces

Project the Poisson equation in (A5) onto $Y$. Define $X=\Phi'+(\ell+1)\Phi/r-\gamma U$, differentiate $r^2X$ and use $L+\ell+1=(\ell+1)^2$. This gives

$$
\begin{aligned}(r^2\Phi')'-L\Phi&=(r^2\gamma U)'-r\gamma LV,\\(r^2X)'&=(\ell+1)rX+r\gamma[(\ell+1)U-LV].\end{aligned}\tag{A15}
$$

Expanding the left side of the second line as $r(rX)'+rX$ gives the last row of (12). At degree zero there is no tangential harmonic. The first line and regularity at the centre give $\Phi'=\gamma U$. Boundary and source matching determine the additive constant in the potential.

In an inviscid fluid $\mu=0$, so $F=G=0$, $S=2E$ and $H_S=E$. For $\ell>0$ the tangential equation in (A13) fixes the stress. Put $a=rU$, $b=rV$, $p=\Phi$ and $h=E/\rho$. Use $E=\rho v_P^2D$ and the definition of divergence to obtain

$$
h=gU-\omega^2 b-p,\qquad a'=-a/r+Lb/r+rh/v_P^2 .\tag{A16}
$$

The terms $2E/r$ and $S/r$ cancel in the radial equation. With $\beta=(\ln\rho)'$, substitute $E'/\rho=h'+\beta h$ and differentiate (A16).

$$
\begin{aligned}h'+\beta h&=-\omega^2U-p'-g(D-U')+g'U,\\h'&=g'U+gU'-\omega^2b'-p',\\\omega^2b'&=\omega^2 U+(\beta+g/v_P^2)h .\end{aligned}\tag{A17}
$$

Set $N_b^2=-g(\beta+g/v_P^2)$ and eliminate $h$ using (A16) to recover (14). This requires $\omega\ne0$. A nonzero complex shift in (2) permits a zero real frequency. Appendix B1 describes the effective buoyancy frequency in the code.

Across an interface without a surface source, brackets denote the shallow side minus the deep side. Integrate the Poisson and momentum equations and impose continuity of potential and normal displacement. At a fluid–solid boundary,

$$
[U]=[E]=[\Phi]=0,\quad [\Phi']=[\gamma U],\quad [X]=0,\qquad F_{\rm solid}=G_{\rm solid}=0 .\tag{A18}
$$

A fluid may slip tangentially. Welded solids also require continuous $V,W,F,G$. In vacuum the potential decays as $r^{-\ell-1}$, so the outer free surface has $E=F=G=X=0$. At a source apply the nonhomogeneous jumps of Section 6.

(qssp-propagation)=
## Radial propagation and source matching

### 1  Radial model and frequency sampling

For fixed source depth, receivers sample one boundary value problem. At each frequency and spherical harmonic degree we construct the solution spaces satisfying the outer and inner boundaries, match them at the source and multiply the stored receiver bases by the common source coefficients. Receivers may straddle the source.

Depth $z$ increases downward and radius $r$ outward. Convert reference radius $R$, atmospheric thickness $h_a$ and depths to metres. Subscripts $s$ and $j$ denote the source and a receiver.

$$
r=R+h_a-(z+h_a)=R-z,\qquad r_s=R-z_s,\quad r_j=R-z_j .\tag{1}
$$

`qpgetinp.f` converts the spectral window $T$, output step $d$ and suppression factor $0<\eta<1$ into a working grid. $N$ is the smallest power of two at least $1+\operatorname{nint}(T/d)$, with a minimum of four.

$$
\Delta t=\frac{T}{N-1},\quad\Delta f=\frac1{N\Delta t},\quad f_i=\frac{\ln\eta}{2\pi}\Delta f,\quad\omega_k=2\pi(k\Delta f+\mathrm i f_i).\tag{2}
$$

$$
N_f=\min\left(\frac N2,1+\operatorname{nint}\frac{f_{\max}}{\Delta f}\right),\quad 0\le k<N_f,\quad f_c=(N_f-1)\Delta f .\tag{3}
$$

The inverse transform has a positive exponent. The complex shift damps the forward integrand by $\eta$ per period and is undone after inversion. At least one positive frequency bin is required.

For solids, `qpqmodel.f` constructs complex P and S velocities separately. Write $q$ for the corresponding quality factor and $a$ for the optional logarithmic dispersion term.

$$
\tilde v=v(1+a/q)\frac{1+\mathrm i\,{\bf1}_{f>0}/(2q)}{|1+\mathrm i\,{\bf1}_{f>0}/(2q)|},\qquad a=\frac1\pi\ln\frac{\min(1,\max(f,0.00025))}{1}.\tag{4}
$$

With dispersion off set $a=0$. Frequencies are in Hz. Density $\rho$ gives the complex shear, Lamé and longitudinal moduli.

$$
\mu=\rho\tilde v_S^2,\quad\lambda=\rho\tilde v_P^2-2\mu,\quad K=\lambda+2\mu.\tag{5}
$$

### 2  Harmonic expansion and tractions

Use a scalar harmonic $Y$ and the unit-sphere gradient $\nabla_S$. Write $L=\ell(\ell+1)$. The surface eigenvalue equation and the zero divergence of the transverse gradient separate radial, spheroidal and toroidal motion. Pair the toroidal sign convention with its source coefficient.

$$
\Delta_S Y=-LY,\quad {\bf u}=U Y{\bf e}_r+V\nabla_S Y+W({\bf e}_r\times\nabla_S Y).\tag{6}
$$

The radial divergence is $(r^2U)'/r^2$ and the tangential divergence is $-LV/r$. Substitute into isotropic Hooke's law and project the traction onto the three basis vectors. Primes denote radial derivatives.

$$
D=U'+(2U-LV)/r,\qquad E=\lambda D+2\mu U'.\tag{7}
$$

$$
F=\mu[V'+(U-V)/r],\qquad G=\mu(W'-W/r).\tag{8}
$$

Eliminating $D$ gives all three derivatives in a solid without differencing adjacent receiver depths.

$$
U'=\frac{E-\lambda(2U-LV)/r}{K},\quad V'=\frac F\mu-\frac{U-V}r,\quad W'=\frac G\mu+\frac Wr.\tag{9}
$$

Toroidal motion has no dilation. The tangential momentum equation is

$$
G'+\frac{3G}{r}+\left[\rho\omega^2-\frac{\mu(L-2)}{r^2}\right]W=0.
$$

Setting $H=rG$ gives the toroidal system

$$
r\frac{d}{dr}\binom{W}{H}=\begin{pmatrix}1&1/\mu\\\mu(L-2)-\rho\omega^2 r^2&-2\end{pmatrix}\binom{W}{H}.\tag{10}
$$

There is no toroidal motion at $\ell=0$. Fluids transmit no shear traction, so SH does not cross disconnected solid regions. The free surface has zero traction and the centre admits regular solutions. Welded solid interfaces preserve displacement and traction.

### 3  Self-gravitating spheroidal system

Let $\Phi$ be the potential perturbation in the solver's sign convention, $g$ the background acceleration and $\gamma=4\pi G_N\rho$. Mass conservation gives $\delta\rho=-\nabla\cdot(\rho{\bf u})$ and $\nabla^2\Phi=-4\pi G_N\delta\rho$. Define scaled variables to eliminate density derivatives.

$$
x=(rU,r^2 E,rV,r^2 F,\Phi,rX)^T,\qquad X=\Phi'+(\ell+1)\Phi/r-\gamma U .\tag{11}
$$

Multiplication by $r^2$ gives $(r^2\Phi')'-L\Phi=(r^2\gamma U)'-r\gamma LV$. Substitution of $X$ gives the last two rows below. The two kinematic equations give rows one and three. Set $A=\lambda/K$ and $B=\mu(1+2A)$.

Let $S$ be the harmonic coefficient of the horizontal stress trace. Equation (A13) gives $(r^2E)'=r(S+LF)-\rho r^2(\omega^2U+b_r)$. Insert (A12) and (A14) in both momentum equations to obtain rows two and four.

$$
\begin{aligned}r x_1'&=(1-2A)x_1+x_2/K+LAx_3,\\r x_2'&=(4B-4\rho gr-\rho\omega^2r^2)x_1+2Ax_2\\&\quad+L(\rho gr-2B)x_3+Lx_4+\rho r^2[(\ell+1)x_5-x_6],\\r x_3'&=-x_1+2x_3+x_4/\mu,\\r x_4'&=(\rho gr-2B)x_1-Ax_2-x_4-\rho r^2x_5\\&\quad+[2\mu(2L(1-\mu/K)-1)-\rho\omega^2r^2]x_3,\\r x_5'&=\gamma x_1-(\ell+1)x_5+x_6,\\r x_6'&=\gamma[(\ell+1)x_1-Lx_3]+\ell x_6.\end{aligned}\tag{12}
$$

This is the coupled matrix in `qpdifmats.f`. The exterior potential decays as $r^{-\ell-1}$ and has $X=0$ outside. The Q spectrum reconstructs the potential derivative with the density on the outer side of the receiver interface.

#### Checking the radial momentum row

Consider row two of (12). Equation (11) gives $r\Phi'=x_6-(\ell+1)x_5+\gamma x_1$. In (A12) the $\gamma x_1$ terms cancel. Using (A14) for the trace gives

$$
r b_r=x_6-(\ell+1)x_5+\frac{g}{r}(4x_1-Lx_3),
\qquad
r^2 S=2Ax_2+2B(2x_1-Lx_3).
$$

Multiply (A13) by $r$ and insert $x_2=r^2E$ and $x_4=r^2F$. Keeping elastic, inertial and gravitational terms separate gives

$$
\begin{aligned}
r x_2'={}&2Ax_2+2B(2x_1-Lx_3)+Lx_4-\rho\omega^2r^2x_1\\
 &-\rho gr(4x_1-Lx_3)+\rho r^2[(\ell+1)x_5-x_6].
\end{aligned}
$$

Collecting the coefficients of $x_1$ and $x_3$ yields row two. The two radius factors have different origins. The surface divergence in (A11) contributes $1/r$, leaving $r$ after multiplication by the area factor $r^2$. The final multiplication by $r$ writes the derivative as $d/d\ln r$.

### 4  Fluids, degree zero and propagation

In a fluid $\mu=0$ and tangential momentum becomes algebraic. Denote the effective complex sound speed by $v_P$ and buoyancy frequency by $N_b$. Put $a=rU,\ b=rV,\ p=\Phi,\ q=rX$ and eliminate pressure using tangential momentum.

$$
r^2 E=\rho(ga\,r-\omega^2 r^2 b-r^2p),\qquad N_b^2=-g[(\ln\rho)'+g/v_P^2].\tag{13}
$$

Insert $E=\rho v_P^2D$ and this constraint into continuity and radial balance to obtain `qpdifmatl.f`. Atmospheric sound speed and buoyancy also depend on the isothermal option and frequency.

$$
\begin{aligned}a'&=(g/v_P^2-1/r)a+(L/r-\omega^2r/v_P^2)b-rp/v_P^2,\\b'&=(1-N_b^2/\omega^2)a/r+N_b^2(b+p/\omega^2)/g,\\rp'&=\gamma a-(\ell+1)p+q,\qquad rq'=\gamma[(\ell+1)a-Lb]+\ell q.\end{aligned}\tag{14}
$$

At degree zero all transverse terms vanish. `qpdifmat0.f` integrates only $x_1,x_2,\Phi$ using the radial parts of rows one and two and $r\Phi'=\gamma x_1$. A constant potential is allowed below the source.

For $x'=A_\ell x$, let the columns of $F$ be independent solutions. Eliminate $c$ from $x_a=F_a c$ to obtain the propagator and its composition rule.

$$
P_{ba}=F_bF_a^{-1},\quad x_b=P_{ba}x_a,\qquad P_{ca}=P_{cb}P_{ba}.\tag{15}
$$

The uncoupled branch uses spherical Bessel functions and stable ratios. The coupled branch uses radial integration. For gravity enabled let $h=\sqrt{(f/f_g)^2+(\ell/\ell_g)^2}$. Use the coupled field for $h\le1$ and the uncoupled field for $h\ge1.2$. In between use

$$
Y=(1-w)Y_g+wY_0,\quad w=\sin^2\left[\frac{\pi(h-1)}{0.4}\right].\tag{16}
$$

(qssp-depths)=

### 5  Stable propagation at multiple depths

Products of $P$ mix exponentially growing and decaying solutions. Let the columns of $B_0$ satisfy either the outer or inner boundary. During propagation to the source, each step applies a right transformation $T_k$ for orthogonalization, wave scaling or interface constraints.

$$
B_{k+1}=P_{k+1,k}B_kT_k,\qquad B_n=P_{n,0}B_0T_0\cdots T_{n-1}.\tag{17}
$$

In the uncoupled solid branch write $C=F^{-1}B$ in the local mode basis. A selector $S$ picks even rows on the outer sweep and odd rows on the inner sweep. With diagonal wave factors $D$, the transformation $T=(SC)^{-1}D$ normalizes the dominant block to $D$.

$$
(SC)T=D,\qquad C T=C(SC)^{-1}D .\tag{18}
$$

At a receiver interface $k_j$, store $B_{k_j}$. The point stays fixed, while subsequent basis changes act on the stored columns. For matched source coefficients $a$, backward substitution of $a_k=T_k a_{k+1}$ yields

$$
C_j=B_{k_j}T_{k_j}\cdots T_{n-1},\qquad x_j=C_j a,\qquad P_{n,k_j}C_j=B_n .\tag{19}
$$

At each update, right-multiply captured receiver bases on that side by the same transformation. A further left propagation would move the receiver. Induction starts at $C_j^{(k_j)}=B_{k_j}$ and uses

$$
C_j^{(k+1)}=C_j^{(k)}T_k,\qquad P_{k+1,k_j}C_j^{(k+1)}=P_{k+1,k}B_kT_k .\tag{20}
$$

At a solid-to-fluid transition choose the column $p$ with largest absolute shear traction. Eliminate shear in the other columns, apply the same elimination to the receiver bases and drop the pivot column. In the gravity branch each projection and normalization updates the receiver columns in turn.

$$
B_i\leftarrow B_i-B_p\,B_{4i}/B_{4p},\qquad C_{ji}\leftarrow C_{ji}-C_{jp}\,B_{4i}/B_{4p}.\tag{21}
$$

### 6  Source matching and interface conventions

Undo the state scaling at the local radius. Let $B^+,B^-$ denote the physical bases on the shallow and deep sides of the source. The two solutions satisfy their boundary conditions, with the source jump defined as shallow minus deep. Solve for four independent jumps together.

$$
D_r=\operatorname{diag}(r^{-1},r^{-2},r^{-1},r^{-2},1,r^{-1}),\qquad B^\pm=D_{r_s}B_n^\pm .\tag{22}
$$

$$
\begin{bmatrix} B^+&-B^-\end{bmatrix}\binom{A^+}{A^-}=J,\qquad J=\begin{bmatrix}I_4\\0_{2\times4}\end{bmatrix}.\tag{23}
$$

For a solid spheroidal source each side supplies three columns. A single six-dimensional solve in `cdsvd500` yields two $3\times4$ blocks. The complete unit-jump response at each receiver is

$$
\mathcal Y_j=\begin{cases}D_{r_j} C_j^+ A^+,&z_j<z_s,\\ D_{r_j} C_j^- A^-,&z_j\ge z_s.\end{cases}\tag{24}
$$

Equality selects the deeper side in `qpsprop.f`. Toroidal motion has one column per side, $J=I_2$ and scaling $\operatorname{diag}(1,1/r)$. A fluid source retains rows $1,2,5,6$ with two columns per side and two radial jumps.

The monopole potential admits a constant offset $c$. Using coordinate vectors $e_i$, the three-row system is

$$
[B^+,-B^-,-e_3]\begin{pmatrix}a^+\\a^-\\c\end{pmatrix}=[e_1,e_2].\tag{25}
$$

Add $c$ to the deep potential. For turning-point filtering, repeat matching at the specified inner boundary and subtract that field. Reuse the normalized upper states and reconstruct lower states for the new boundary.

$$
Y_{\rm band}=Y_{\rm deep\ boundary}-Y_{\rm shallow\ boundary}.\tag{26}
$$

A coincident point source and receiver are singular. The equal-depth rule specifies the side only. Check sensitivity to finite source radius and bandwidth.

(qssp-cutoff)=
## Degree estimation and adaptive truncation

### 7  Evanescent decay and truncation

For a constant-speed sublayer, $k_r^2\simeq(\omega/v)^2-L/r^2$. The starting-layer estimate uses real frequency and $c=\sqrt{\ell\lvert\ell-1\rvert}$. Set $k=2\pi f/v$ and restrict the integration to $a=kr_{\rm lo}<b=\min(c,kr_{\rm hi})$ in the evanescent region.

$$
I=\int_{r_{\rm lo}}^{b/k}\sqrt{c^2/r^2-k^2}\,dr=\int_a^b\frac{\sqrt{c^2-x^2}}x\,dx .\tag{27}
$$

With $t=\sqrt{1-(x/c)^2}$ we have $dx/x=-t\,dt/(1-t^2)$. Put $t_a=t(a)$ and $t_b=t(b)$ to obtain

$$
I=c\int_{t_b}^{t_a}\frac{t^2}{1-t^2}\,dt=c\left[\operatorname{atanh}(t)-t\right]_{t_b}^{t_a}.\tag{28}
$$

Near a turning point direct subtraction loses precision. Rationalize the difference and apply the inverse hyperbolic tangent subtraction formula. Write $u=\delta/(1-t_a t_b)$.

$$
\delta=t_a-t_b=\frac{(b-a)(b+a)}{c^2(t_a+t_b)},\quad I/c=u t_a t_b+\sum_{j=1}^\infty\frac{u^{2j+1}}{2j+1}.\tag{29}
$$

`qpdecay.f` keeps terms through $u^{11}$ for $u<0.03$. For $t_at_b>0.95$ or $u>0.9$ it uses the logarithmic expression. At zero real frequency use the radius ratio directly.

$$
I=c\left[\ln\frac{b(1+t_a)}{a(1+t_b)}-\delta\right],\qquad I_{k=0}=c\ln\frac{r_{\rm hi}}{r_{\rm lo}} .\tag{30}
$$

Stop when integrated attenuation exceeds $A_*$. The nominal attenuation factor $e^{-A_*}$ with default $A_*=24$ does not bound time-series error. Atmospheric buoyancy retains its original estimate.

Extend the common interval beyond the shallowest and deepest receivers and include the source. Restrict SH to connected solids. With positive slowness and degree inputs and zero tolerance, use the largest low-frequency starting degree $\ell_0$ over all depths in the original rule.

$$
\ell_u=\min(\ell_{\rm cut},\max(\ell_0,\lfloor 2\pi R f_c p_{\rm cut}\rfloor)),\quad \ell_f=\min(\ell_u,\ell_0+\lfloor(\ell_u-\ell_0) f/f_c\rfloor).\tag{31}
$$

#### Estimating the first cutoff

A propagation boundary limits the radial interval at fixed degree. A harmonic cutoff limits the number of degrees retained at fixed frequency. To choose the latter, let $r_s$ and $r_j$ denote source and receiver radii. With $\lambda_\ell=\ell(\ell+1)$, the spherical Laplacian in (A8) gives horizontal wavenumber $\sqrt{\lambda_\ell}/r$. At nonzero frequency a wave can propagate radially where

$$
k_r^2\simeq(2\pi f/v)^2-\lambda_\ell/r^2\ge0
\quad\Longrightarrow\quad
\frac{\sqrt{\lambda_\ell}}{2\pi f}\le\frac{r}{v}.\tag{31a}
$$

For a wave that propagates along the entire radial path, the smallest $r_i/v_i$ is restrictive. Sample the interface speeds on both sides when available, using $v_S$ in solids and $v_P$ in fluids. Dividing the angular ray parameter by $r_s$ converts it to horizontal slowness at the source. As in SPGRN, the estimate adds a 25 percent margin and covers every receiver in the batch.

$$
p_{sj}=\frac{1.25}{r_s}\min_{i\in\mathcal I_{sj}}\frac{r_i}{v_i},
\qquad p_s=\max_j p_{sj},\qquad K(f)=\lceil 2\pi R f p_{\rm cut}\rceil .\tag{31b}
$$

A positive maximum slowness replaces $p_s$. Normally $p_{\rm cut}=p_s$. If the minimum turning depth lies more than one layer below the source, set $t=r_{\rm turn}/R$ at the top of that layer and take $p_{\rm cut}=\min(p_s,t(1+t^2/2)/v_{\rm turn})$. QSSP uses Earth radius $R$ in $K$ and the actual FFT frequency in Hz. Use km with s/km. The estimate uses $\sqrt{\lambda_\ell}\simeq\ell+1/2$ at large degree. Evanescent contributions can extend above $K$.

At zero frequency the integrals in (30) telescope across adjacent sublayers. For a point source the leading radial decay is $\exp(-c\,a_j)$. A source disk of radius $a$ introduces the angular scale $a/r_s$ through (44). Use the larger scale for the initial estimate.

$$
\sum_i c\ln\frac{r_{i,\rm hi}}{r_{i,\rm lo}}
=c\left|\ln\frac{r_s}{r_j}\right|=c\,a_j,\qquad b_j=\max(a_j,a/r_s).\tag{31c}
$$

With $c\simeq\ell$, six decay lengths give the trial value $6/b_j$. Bound this initial guess to control cost. The disk scale is a smoothing heuristic, since its coefficients need not decay exponentially.

$$
H_j=\begin{cases}
\max(48,\min(2500,\lceil6/b_j\rceil)),&b_j>0,\\
2500,&b_j=0,
\end{cases}\qquad H=\max_j H_j .\tag{31d}
$$

The value 2500 limits only the initial low-frequency estimate. A positive `min_harmonic` instead sets the end of the original search. Starting at 12, test $c\,a_j>A_*$ through the supplied degree. If none pass, use one degree above the input, or 12 if the input is below 12. Thus this parameter is a search limit. The final cutoff may lie on either side of it.

#### Measuring the change between two cutoffs

Let $n$ be the highest computed degree. The six columns in (32) have orders $m=(0,0,0,1,1,2)$. Multiply each complex spectrum in (33) by $D_\ell$ from (44) or Section 11.1, or by one for a point source, to get $u_\ell$. Work on copies. The stored radial spectra remain independent of station coordinates and output choices.

At a point source's depth the spectrum can grow with degree. Fit the reference $b_\ell$ of (39h3) with $L=n$. Set $b_\ell=0$ for rejected fits, unequal radii or nonzero source windows. Reserve the upper neighbour and compare two tapered sums of the residual.

$$
v_\ell=u_\ell-b_\ell,\qquad N=n-1,\quad
M=\lfloor0.9N\rfloor,\quad k_t=\lfloor4t/5\rfloor .\tag{31e}
$$

$$
W_t(\ell)=\begin{cases}
1,&\ell\le k_t,\\
\cos^2\!\left(\dfrac{\pi(\ell-k_t)}{2(1+t-k_t)}\right),&k_t<\ell\le t,\\
0,&\ell>t .
\end{cases}\tag{31f}
$$

For $S_t=\sum_{\ell=m}^N W_t(\ell)v_\ell P_\ell^m(x)$, orthogonality removes cross terms from the integral of $|S_N-S_M|^2$. Each surface gradient contributes one factor $\lambda_\ell$ to the squared norm by (A8). A second factor weights sensitivity to second derivatives.

$$
\frac12\int_{-1}^1 P_\ell^m P_k^m\,dx
=\delta_{\ell k}\frac{(\ell+m)!}{(2\ell+1)(\ell-m)!},\qquad
w_{\ell h}=\frac{(\ell+m)!\,\lambda_\ell^h}{(2\ell+1)(\ell-m)!} .\tag{31g}
$$

Normalize the squared change $B$ by the original tapered power $A$. Omit zero or underflowing denominators. Use $\lambda_\ell^0=1$ even for degree zero. For $h=0$ the numerator is the squared $L_2$ change under $dx/2$.

$$
\begin{aligned}
B&=\sum_{\ell=m}^N w_{\ell h}|v_\ell|^2[W_N(\ell)-W_M(\ell)]^2,\\
A&=\sum_{\ell=m}^N w_{\ell h}|u_\ell|^2 W_N(\ell)^2 .
\end{aligned}\tag{31h}
$$

The exponent $h$ counts the tangential derivatives, including those in the vector harmonics. For displacement $(U,V,W)$ take $h=(0,1,1)$. For gradients $(U,V,W,E,F,G)$ take $(1,2,2,0,1,1)$ and for gravity $(P,Q)$ take $(1,0)$.

#### Adaptive extension and stopping conditions

The taper can hide an inaccurate extrapolation. For an equal-depth point source also check the untapered residual on all degrees above the fit interval through $N$, even when the fit sampled only some degrees.

$$
T=\sum_{\ell=\lfloor0.85n\rfloor+1}^N w_{\ell h}|v_\ell|^2,\quad
\epsilon_{j,m,u,h}^2=\frac{1}{A}
\begin{cases}
\max(B,T),& r_j=r_s,\ a=0,\\
B,&\text{otherwise}.
\end{cases}\tag{31h1}
$$

At equal depth for a point source, combine gravity terms within each source column. The tangential acceleration is a surface gradient of $P$ divided by $r_j$ and the radial term uses $Q$. The two components are orthogonal. Use $X_g=X_{P,1}/r_j^2+X_{Q,0}$ for each $X=A,B,T$ before taking the maximum in (31h1). This puts both components in the same units. Test all other variables separately.

For positive `harmonic_tolerance` $\tau$, require all groups at every receiver depth to pass.

$$
\epsilon(f,n)=\max_j\max_{g}\max_{(m,u,h)\in g}\epsilon_{j,m,u,h}
\le \tau .\tag{31i}
$$

#### Why test the residual?

Applying the difference transform (38a) twice would test the field multiplied by $(1-\cos\Delta)^2$. That weight is $\Delta^4/4+O(\Delta^6)$ close to the source. The corresponding squared norm gives very little weight to the region in which stress changes most quickly. The two recurrences can also subtract nearly equal complex numbers at high degrees. Equations (31h)–(31h1) test the spectrum left after removing the fitted singular part, before taking angular differences.

This criterion estimates sensitivity to degree truncation. The separate fit check (39h) asks how well a reference predicts measured high degrees. Neither check samples receiver angles. A restricted slowness band can therefore have the same stored radial spectra as the full field even though the synthesis in Section 10 differs.

#### Degree budget

A positive `max_harmonic` sets the hard cap $C$. With zero input, use $K_s=\lceil 2\pi R f_c p_s\rceil$ before any turning-point filter and reserve extra degrees for evanescent tails. Solving $\exp(-n b)=\exp(-12)\tau^2$ for $n$ gives a conservative planning scale. The floor on $b$ keeps this empirical budget finite for nearly equal radii.

$$
C_{\rm auto}=K_s+
\begin{cases}
\displaystyle\max\!\left(H,\max_j\left\lceil
\frac{12+2\ln(1/\tau)}{\max(b_j,10^{-3})}\right\rceil\right),&\tau>0,\\
H,&\tau=0 .
\end{cases}\tag{31j}
$$

#### Choosing the next degree

For $\tau>0$, let $n_-$ be the cutoff accepted at the preceding frequency. Use zero for the first frequency or after an unmet tolerance. Test all groups again at the current frequency. Let $e_i=\epsilon(f,n_i)$ and $U_i=\max(32,\lceil n_i/2\rceil)$.

If $e_{i-1}>e_i>\tau$, extrapolate $\log e$ linearly to $\log\tau$ and add a 5 percent margin. On the first trial with $n_->0$ and $e_0>\tau$, use $d_0=0.08n_0\log(e_0/\tau)$ instead. If neither rule applies, set $s_i=U_i$. Here $\epsilon_{\rm mach}$ is machine precision.

$$
\begin{aligned}
n_0&=\min\{C,\max(48,H+K(f),\lfloor0.98n_-\rfloor)\},\\
d_i&=\frac{1.05(n_i-n_{i-1})\log(e_i/\tau)}
{\max(\epsilon_{\rm mach},\log(e_{i-1}/e_i))},\\
s_i&=\min\{U_i,\max(32,\lceil n_i/25\rceil,\lceil d_i\rceil)\},\\
n_{i+1}&=\min\{C,n_i+s_i\}.
\end{aligned}\tag{31k}
$$

Extend only if there is room and the path filter leaves the trial intact. Reuse the unit-jump solutions already computed. Refresh the auxiliary tables for the new range and solve only for additional degrees across the batch. Evaluate Hankel ratios on demand at radiation boundaries.

With $\tau=0$ and any automatic input, use $\min(C,H+K(f))$ without testing. For three positive controls and $\tau=0$, use (31). Path filters can lower the cutoff. If $N<8$ or an equal-depth point source has $n<48$, the test returns 1 for all groups.

With automatic estimation or refinement, an explicit cap $C<K_s$ triggers `WARNING: degree limit below estimated band` for that source. For $\tau>0$, the solver reports `WARNING: harmonic tolerance unmet` if (31i) fails and no extension is possible. The same warning applies when $C<K(f)$ and the minimum turning-depth filter is inactive (`lylwa=0`), even if (31i) passes. The solver still writes the spectrum. This per-frequency check uses $K(f)$ alone, so a cap below $H+K(f)$ may still cover the band. Repeat with a larger cap and compare signed waveforms, including stress at the nearest receivers. A small measured change does not bound the unknown tail or the relative error of a single component at a radiation node.

At the source depth $A$ itself may grow with $n$. Check small offsets independently. The tolerance controls a relative spectral indicator, with no guarantee that the signed stress error decreases as $n$ grows. Section 10 selects the difference order during synthesis without changing the stored degrees.

At equal depth, test the point-source solution at nonzero offsets. Change the degree limit, tolerance and radial decay threshold separately and compare the signed traces. Check the actual degrees in the log. A pair of runs at the same cutoff provides no evidence of convergence. Where the medium is continuous, a second check is to approach the target depth from either side at fixed nonzero distance.

(qssp-sum)=
## Harmonic summation and stress recovery

### 8  From unit jumps to Green spectra

Use coordinate vectors $e_i$. Multiply the spheroidal unit-jump solution by a column $b$ and the toroidal solution by $d$. The point-source expansion and area $r_s^2d\Omega$ give $s_\ell=(2\ell+1)/(4\pi r_s^2)$. Set $a_s=(\tilde v_{S,s}/\tilde v_{P,s})^2$.

Forces give traction jumps. Radial moment derivatives give displacement jumps. Projection of tangential derivatives onto the surface gradient divides by its squared norm $L$. Substitution of the constitutive relations gives the six source channels of `qpgrnspec.f`.

$$
\begin{aligned}b_1&=-s_\ell e_2,\quad d_1=d_2=d_3=0,\\b_2&=s_\ell[e_1/K_s-(4a_s/r_s)e_2+(2a_s/r_s)e_4],\\b_3&=s_\ell[e_1/K_s+(3-4a_s)(e_2-e_4/2)/r_s],\\b_4&=-s_\ell e_4/L,\quad d_4=-s_\ell e_2/L,\\b_5&=s_\ell e_3/(L\mu_s),\quad d_5=s_\ell e_1/(L\mu_s),\\b_6&=-s_\ell e_4/(Lr_s),\quad d_6=s_\ell e_2/(Lr_s).\end{aligned}\tag{32}
$$

Here $K_s=\rho_s\tilde v_{P,s}^2$ and $\mu_s=\rho_s\tilde v_{S,s}^2$. Channels are radial force, explosion, axial deviator, horizontal force, dip slip and strike slip. Channels 4 and 5 require $\ell\ge1$ and channel 6 requires $\ell\ge2$. Shear-source formulas require a solid.

$$
\begin{aligned}(U,E,V,F,\Phi,X)^T&=\mathcal Y_j b_i,\qquad (W,G)^T=\mathcal Y_{T,j}d_i,\\P&=\Phi,\qquad Q=X+4\pi G_N\rho_{\rm above}U-(\ell+1)\Phi/r_j.\end{aligned}\tag{33}
$$

Set the overlying density to zero at the outer boundary. Eight sequential binary files store U, V, W, E, F, G, P and Q. W and G have three columns each, the rest six each, for 42 double-complex values per frequency and degree.

### 9  Six unit sources and harmonic sums

Use radial, south and east as $r,\theta,\phi$ at the source. Azimuth $a$ runs from south toward east. Project the symmetric moment tensor $M$ and single force $F$ onto the angular orders.

$$
e=\operatorname{tr}(M)/3,\quad c=M_{rr}-e,\quad d=(M_{\theta\theta}-M_{\phi\phi})/2,\quad h=M_{\theta\phi}.\tag{34}
$$

$$
\begin{aligned}(w_1,w_2,w_3)&=(F_r,e,c),\\w_4&=F_\theta\cos a+F_\phi\sin a,\quad w_7=F_\theta\sin a-F_\phi\cos a,\\w_5&=M_{r\theta}\cos a+M_{r\phi}\sin a,\\w_8&=M_{r\theta}\sin a-M_{r\phi}\cos a,\\w_6&=h\sin2a+d\cos2a,\qquad w_9=h\cos2a-d\sin2a.\end{aligned}\tag{35}
$$

Evaluating these expressions at six unit tensors gives the six weight columns in `qpwvint.f`. Orders are $m=0$ for channels 1–3, $m=1$ for 4–5 and $m=2$ for 6. The transverse projection uses $w_7,w_8,w_9$ for channels 4–6. A unit off-diagonal source sets both symmetric entries to one. Do not double its weight again.

With epicentral angle $\Delta$, put $x=\cos\Delta$. `legendre.f` omits the Condon–Shortley phase and removes $\sin^m\Delta$ before caching. From $P_\ell^m=(1-x^2)^{m/2}d^mP_\ell/dx^m$, differentiation of the Legendre recurrence gives

$$
H_m^m=(2m-1)!!,\quad H_{m+1}^m=(2m+1)xH_m^m,\quad H_\ell^m=\frac{(2\ell-1)xH_{\ell-1}^m-(\ell+m-1)H_{\ell-2}^m}{\ell-m}.\tag{36}
$$

$$
 u_r(\Delta)=\sum_{\ell}\sum_{i=1}^6 w_i U_{\ell i}\,H_\ell^{m_i}(x)\sin^{m_i}\Delta .\tag{37}
$$

The last expression is the untapered radial sum. Tangential terms use angular derivatives and the transverse gradient of the same harmonics. A source–station polynomial depends on geometry alone, so all frequencies and basis sources can reuse it.

#### Small epicentral angles

For latitudes $\varphi_s,\varphi_r$ and longitude difference $q=\lambda_r-\lambda_s$, `disazi.f` projects the receiver unit radius onto the north, east and radial axes at the source. The identity $1-\cos q=2\sin^2(q/2)$ gives

$$
\begin{aligned}N&=\sin(\varphi_r-\varphi_s)+2\sin\varphi_s\cos\varphi_r\sin^2(q/2),\\ E&=\cos\varphi_r\sin q,\qquad C=\sin\varphi_s\sin\varphi_r+\cos\varphi_s\cos\varphi_r\cos q,\\ \Delta&=\operatorname{atan2}\!\left(\sqrt{N^2+E^2},C\right).\end{aligned}\tag{37a}
$$

The projections retain the small angle even when $C$ rounds to one. Set $s=\sin\Delta$, $L=\ell(\ell+1)$, $A=P_\ell'(x)$, $B=P_\ell''(x)$ and $Y_m=s^m H_\ell^m(x)$. Differentiating the Legendre equation gives $s^2 B'=4xB-(L-2)A$. Thus

$$
\begin{aligned}Y_1&=sA,&\quad\partial_\Delta Y_1&=xA-s^2B,\\ Y_2&=s^2B,&\quad s^{-1}\partial_\Delta Y_2&=(L-2)A-2xB,\\ A(1)&=L/2,&\quad B(1)&=L(L-2)/8.\end{aligned}\tag{37b}
$$

Here $A(1),B(1)$ follow by setting $x=1$ in the Legendre equation and its derivative. Evaluate the combined expressions at the axis without dividing by $s$.

### 10  Spatial filtering and stress recovery

Fix $m$, write $S=\sum_{\ell=m}^\infty a_\ell P_\ell^m(x)$ and take $a_\ell=0$ below $m$. Multiplying $S$ by $1-x$ applies the differential transform of Wang and Wang (2007, eqs. 16–20) to the coefficients.

$$
(\mathcal D_m a)_\ell=a_\ell-\frac{\ell+m+1}{2\ell+3}a_{\ell+1}-\frac{\ell-m}{2\ell-1}a_{\ell-1}.\tag{38}
$$

To see this, expand $xP_\ell^m$ by the three-term recurrence and collect equal degrees.

$$
\begin{aligned}(2\ell+1)xP_\ell^m&=(\ell+m)P_{\ell-1}^m+(\ell-m+1)P_{\ell+1}^m,\\ (1-x)S&=\sum_{\ell=m}^{\infty}(\mathcal D_m a)_\ell P_\ell^m(x).\end{aligned}\tag{38a}
$$

In the notation of Wang et al. (2017, Section 3.3, eqs. 32–34), $F=a$ and $G=\mathcal D_m F$. The second line of their eq. (34) prints $2\ell-3$ under the $F_{\ell-1}$ term. Substituting $\ell-1$ in the first line of (38a) gives $2\ell-1$, as in Wang and Wang (2007, eq. 19) and `qpwvint.f`. Set $m=0$, $F_0=1$ and all other coefficients to zero. Since $(1-x)P_0=P_0-P_1$, $G_1=-1$. The printed denominator gives $+1$.

At fixed $m$ both neighbour weights tend to $1/2$ as $\ell$ grows. To leading order in the weights, one transform gives $-1/2$ times the centred second difference. Applying it twice gives the second-order transform.

$$
(\mathcal D_m a)_\ell\simeq-\tfrac12(a_{\ell+1}-2a_\ell+a_{\ell-1}),\qquad \mathcal D_m^2 a=\mathcal D_m(\mathcal D_m a).\tag{38b}
$$

For similar source and receiver depths, a large, slowly varying near-field background can mask the oscillatory far-field spectrum. Differencing in harmonic degree suppresses this background relative to the oscillations and can reduce spurious phases from truncation. With taper $t_{\ell,d}$ the sum is

$$
S_d(x)=\frac{\sum_\ell t_{\ell,d}(\mathcal D_m^d a)_\ell P_\ell^m(x)}{[2\sin^2(\Delta/2)]^d},\qquad d\in\{0,1,2\}.\tag{39}
$$

For $\Delta>0$ the complete series with all boundary terms and no taper recovers $S$ after division by $(1-x)^d$. This restores the physical near field as well. Near zero, the same division amplifies residual errors by about $(2/\Delta^2)^d$. Use the direct form at $\Delta=0$.

For a finite band, differencing shifts coefficients across unequal taper weights and the cutoff can depend on $d$. Two orders can therefore give different sums and an abrupt change of order can cause a jump.

(qssp-kummer)=

#### Kummer subtraction and the residual series

Choose a reference spectrum $b_\ell$ with a known sum $R_m$ that captures the slowly varying part of $a_\ell$. Subtract it before summation and add back its analytic field. Applying (38a) to the residual gives, for $\Delta>0$,

$$
\begin{aligned}R_m(x)&=\sum_{\ell=m}^{\infty}b_\ell P_\ell^m(x),\qquad e_\ell=a_\ell-b_\ell,\\S(x)&=R_m(x)+\frac{1}{(1-x)^d}\sum_{\ell=m}^{\infty}(\mathcal D_m^d e)_\ell P_\ell^m(x).\end{aligned}\tag{39a}
$$

Wang and Wang (2007, eq. 3) explain this separation for a Hankel integral. Their eqs. (24)–(27) treat a static surface mass load. They subtract the high-degree limits $h_\infty$ and $l_\infty$ of the load Love numbers $h_n$ and $n l_n$, respectively, and restore the corresponding fields analytically. Sections 4.3 and 5 discuss combining this method with differencing near the source. Dynamic moment tensors require their own reference spectra.

When the Kummer correction is active, QSSP2027 fits the reference separately for each source channel and radial spectrum $U,V,W,E,F,G,P,Q$ at each frequency. Use the local notation $L=\ell_f$ for the highest available degree, $s=\sin\Delta$ and $q=1-x=2\sin^2(\Delta/2)$. The fit uses the channel order $m=0,1,2$.

$$
\ell\ge m,\qquad b_\ell=z^\ell\frac{\ell!}{(\ell+m)!}\sum_{k=0}^{p}c_k\left(\frac{\ell}{L}-1\right)^k,\qquad z=\frac{\min(r_s,r_j)}{\max(r_s,r_j)}.\tag{39b}
$$

To sum the basis analytically, expand $X^\ell$ in powers of $e^{\mathrm i\psi}$ and collect the coefficient of order $m$. Comparing with Rodrigues’ formula in the phase convention of (36) gives

$$
[e^{\mathrm i m\psi}]\,X^\ell=\mathrm i^m\frac{\ell!}{(\ell+m)!}P_\ell^m(x),\qquad X=x+\mathrm i s\cos\psi.\tag{39c}
$$

For $0<z<1$, summing $z^\ell X^\ell$ gives $(1-zX)^{-1}$. Its Fourier coefficients obey

$$
(1-zx)C_n-\frac{\mathrm i zs}{2}(C_{n-1}+C_{n+1})=\delta_{n0}.
$$

The decaying solution is $C_n=(\mathrm i zs/B)^{|n|}/\sqrt H$. Dividing $C_m$ by $\mathrm i^m$ gives

$$
\begin{aligned}H&=(1-z)^2+2zq,\qquad B=(1-z)+zq+\sqrt H,\\ \sum_{\ell=m}^{\infty}z^\ell\frac{\ell!}{(\ell+m)!}P_\ell^m(x)&=s^m\mathcal G,\qquad\mathcal G=\frac{(z/B)^m}{\sqrt H}.\end{aligned}\tag{39d}
$$

Each $z\partial_z$ multiplies a term by $\ell$. Equivalently, expand in an auxiliary variable $t$ and extract the coefficient $[t^k]$.

$$
R_m=\sum_{k=0}^p c_k\left(\frac{z\partial_z}{L}-1\right)^k(s^m\mathcal G)=s^m\sum_{k=0}^p c_k\, k!\,[t^k]\!\left(e^{-t}\mathcal G(ze^{t/L},x)\right).\tag{39e}
$$

For $z=1$ and $\Delta>0$ interpret the sum as its Abel limit $z\to1^-$. The coincident point $z=x=1$ is singular. The analytic reference in (39e) extends to all degrees. Tapering the residual therefore differs from tapering the original finite spectrum.

#### Angular derivatives of the reference field

At fixed $z$, $H_x=-2z$ and $B_x=-z(1+1/\sqrt H)$. Differentiating the logarithm of $\mathcal G$ and then its first derivative gives

$$
\begin{aligned}u&=\frac{z(1+1/\sqrt H)}{B},\qquad A=\frac zH+mu,\qquad \mathcal G_x=A\mathcal G,\\\mathcal G_{xx}&=\mathcal G\left[A^2+2\left(\frac zH\right)^2+m\left(u^2+\frac{z^2}{BH^{3/2}}\right)\right].\end{aligned}\tag{39f}
$$

Differentiate in $\theta=\Delta$ with $\partial_\theta=-s\partial_x$. After factoring out the azimuthal source weights as in (35), let $(\kappa_0,\kappa_1,\kappa_2)=(0,-1,2)$. In an orthonormal frame on the unit sphere the two gradient components and covariant Hessian follow from $H_{\phi\phi}=x y_\theta/s-m^2y/s^2$ and $H_{\theta\phi}=\partial_\theta y_\phi$. Collect powers of $s$ before evaluating.

$$
\begin{aligned}y&=s^m\mathcal G,\qquad y_\theta=mxs^{m-1}\mathcal G-s^{m+1}\mathcal G_x,\\y_\phi&=\kappa_m s^{m-1}\mathcal G,\\H_{\theta\theta}&=m(m-1)s^{m-2}\mathcal G+s^m[-m^2\mathcal G-(2m+1)x\mathcal G_x+s^2\mathcal G_{xx}],\\H_{\phi\phi}&=-m(m-1)s^{m-2}\mathcal G-s^m(m\mathcal G+x\mathcal G_x),\\H_{\theta\phi}&=\kappa_m[(m-1)xs^{m-2}\mathcal G-s^m\mathcal G_x].\end{aligned}\tag{39g}
$$

Omit terms with zero prefactors before evaluating powers of $s$ on an axis. The six quantities, in order, correspond to `y`, `dy`, `qy`, `htt`, `hpp` and `htp` in the direct sum. For each degree the negative trace $-H_{\theta\theta}-H_{\phi\phi}$ supplies $\ell(\ell+1)y$. Apply the same coefficient extraction (39e) to all these kernels. Only the remaining spectra need numerical summation.

#### Fitting and testing the reference

For unequal radii, the full-wave point-source calculation tries (39b) when $L\ge48$ and $3\le-L\log z\le24$. Fit degrees $\lfloor0.60L\rfloor$ through $\lfloor0.85L\rfloor$ by QR with two orthogonalization passes. Test $p=0,1,2,3$ in order. Keep the first candidate that meets the following tolerance on the withheld tail $J$.

$$
\frac{\|a-b\|_{2,\,J}^2}{\|a\|_{2,\,J}^2}\le 10^{-5},\qquad J=\{\lfloor0.85L\rfloor+1,\ldots,L\}.\tag{39h}
$$

The relative $L_2$ tolerance is about $0.316\%$. Continue through the cubic fit, replacing the current candidate only if the new relative $L_2$ error on $J$ is at most one tenth of the retained value (a factor of $0.01$ in squared error). Stop early if the retained squared relative error is at most $10^{-20}$. Skip a tail with energy $\sum_{\ell\in J}|a_\ell|^2$ below $10^{-24}$ of the total. A nonzero source window or a restricted slowness band disables the Kummer correction. If no fit is accepted, take $b=0$ for that spectrum. The validation test measures agreement within the computed band and gives no bound on the uncomputed tail.

(qssp-abel)=

#### Equal-depth point sources and the Abel limit

For $r_j=r_s$, the factor $z^\ell$ in (39b) equals one. The source weights and angular derivatives can then grow with degree. Consider the angular delta expansion that gives the factor $2\ell+1$ in (32). At the equator of the source frame, $P_{2k}(0)=(-1)^k\binom{2k}{k}4^{-k}\sim(-1)^k/\sqrt{\pi k}$. Thus the even terms of $(2\ell+1)P_\ell(0)$ grow in magnitude. Increasing the cutoff of this ordinary series cannot recover its value off the source.

To separate the singular part, insert a convergence factor $\rho^\ell$, $0<\rho<1$, in the reference series. For fixed $q>0$, $H\to2q$ and $B\to q+\sqrt{2q}$ as $\rho\uparrow1$ in (39d). With $w=\sin(\Delta/2)$ this gives

$$
\lim_{\rho\uparrow1} s^m\mathcal G(\rho,x)
=\frac{1}{2w}\left(\frac{\cos(\Delta/2)}{1+w}\right)^m .\tag{39h1}
$$

Apply all degree factors in (39e) before taking the limit. The generating function is analytic near $\rho=1$ for fixed $q>0$, so its finite derivatives have the same one-sided limit. For $m=0$, a useful check follows by differentiating $H=1-2\rho x+\rho^2$.

$$
\begin{aligned}
\sum_{\ell=0}^\infty(2\ell+1)\rho^\ell P_\ell(x)
&=(2\rho\partial_\rho+1)H^{-1/2}\\
&=\frac{1-\rho^2}{H^{3/2}}\ \longrightarrow\ 0
\quad (\Delta>0).
\end{aligned}\tag{39h2}
$$

The zero limit away from the source agrees with a delta distribution supported at the source. At $x=1$ the right side is $(1+\rho)/(1-\rho)^2$ and diverges. No finite degree, source-side convention or Abel continuation assigns a physical point value at exact coincidence.

The degree powers used below follow from a local scaling argument. At large horizontal wavenumber $k\simeq(\ell+1/2)/r_s$, the scalar equation $(\partial_\zeta^2-k^2)G=-\delta(\zeta)$ in a local normal coordinate $\zeta$ gives $G=e^{-k|\zeta|}/(2k)$ by continuity and the derivative jump. At $\zeta=0$, the $1/k$ cancels the leading source factor $2\ell+1$. A spatial derivative can contribute a further factor $k$. This motivates a constant leading term for force displacement and an additional power for a moment or a gradient. These are candidate powers for fitting. A layered elastic medium can suppress individual terms.

For a full wavefield that includes a coincident point source and receiver, the solver evaluates those pairs separately on the original tapered band and issues a warning. It applies the equal-depth reference only to nonzero offsets. Exclude the coincident samples from convergence checks and from any interpolation stencil intended to approximate a physical field.

#### Summing the equal-depth reference

For a full wavefield at equal radii, QSSP2027 uses a separate reference for point sources at nonzero distance and $L\ge48$. Write $\beta_{\ell m}=\ell!/(\ell+m)!$ and $y_\ell=(\ell+1/2)/L$. The fit and trial indicator use the powers of $y_\ell$ directly. Only synthesis needs the exponential representation in (39h4).

$$
b_\ell^{\rm fit}=\beta_{\ell m}\sum_{p=-3}^{p_*} c_p y_\ell^p,\qquad
\begin{array}{c|rrrrrrrr}
 &U&V&W&E&F&G&P&Q\\\hline
p_*\text{ (force)} &0&-1&-1&1&0&0&-1&0\\
p_*\text{ (moment)} &1&0&0&2&1&1&0&1
\end{array}\tag{39h3}
$$

Columns 1 and 4 in (32) represent forces. A moment adds one spatial derivative, hence one power of degree. Taking a gradient also contributes one power. The horizontal potentials $V,W$ acquire their angular derivative in synthesis. The table allows for that factor before fitting.

For each inverse power use the Laplace integral below, obtained by substituting $u=t y_\ell$ into the gamma integral. Apply eight-point Gauss–Legendre quadrature on 25 panels with endpoints $t_0^*=0$ and $t_j^*=64\cdot2^{j-25}$ for $1\le j\le 25$. Write $t_i,\omega_i$ for the nodes and weights.

$$
\begin{aligned}
y_\ell^{-k}&=\frac{1}{(k-1)!}\int_0^\infty t^{k-1}e^{-t y_\ell}\,dt,
\qquad z_i=e^{-t_i/L},\\
\sum_{k=1}^3 c_{-k}y_\ell^{-k}&\simeq\sum_i d_i z_i^\ell,
\qquad d_i=\omega_i e^{-t_i/(2L)}\sum_{k=1}^3\frac{c_{-k}t_i^{k-1}}{(k-1)!}.
\end{aligned}\tag{39h4}
$$

Integration by parts gives the fraction of the integral above 64 as $e^{-64y_\ell}\sum_{j=0}^{k-1}(64y_\ell)^j/j!$. At $y_\ell=0.6$ it is below $2\times10^{-14}$ for $1\le k\le3$. This estimate excludes the quadrature error on $[0,64]$.

Let $F_m(\rho,x)=s^m\mathcal G(\rho,x)$, as in (39d). The resulting 200 exponentials and polynomial terms can each be summed analytically. Use (39h1) after differentiation for the nonnegative powers and (39d) at each $z_i<1$ for the other terms.

$$
R_m(x)=\lim_{\rho\uparrow1}\sum_{p=0}^{p_*} c_p
\left(\frac{\rho\partial_\rho+1/2}{L}\right)^p F_m(\rho,x)
+\sum_i d_i F_m(z_i,x).\tag{39h5}
$$

The first sum is empty for $p_*<0$. Use the same quadrature in subtraction and restoration. This bounds the reference at low degree even when the integral approximation there is poor. The residual retains the computed low degrees. Angular derivatives follow from (39f)–(39g).

For the equal-depth fit, sample every $1+\lfloor L/512\rfloor$ degrees from $\lfloor0.60L\rfloor$ through $L$. Divide each spectrum by $\beta_{\ell m}$. Fit through $\lfloor0.85L\rfloor$ and withhold the remaining sampled degrees. Use twice-orthogonalized QR, starting at $p_*$ and adding successively lower powers down to $-3$. Apply (39h) to these scaled samples. A replacement must reduce the squared error below one quarter of the previously accepted value. Stop if the new column has norm at most $10^{-12}$ after projection or if the accepted squared relative error falls below $10^{-20}$. An empty or negligible test signal, or failure of all candidate fits, leaves the original spectrum in the sum.

#### Adaptive choice of difference order

Estimate truncation sensitivity by frequency and observable group. For $h=0$, orthogonality of $P_\ell^m$ under $dx/2$ gives the Parseval norm. Each derivative adds a factor $\ell(\ell+1)$ in this proxy. Take the factor as one for $h=0$.

$$
\|v\|_{m,h}^2=\sum_{\ell=m}^{M_0}\frac{(\ell+m)!}{(2\ell+1)(\ell-m)!}[\ell(\ell+1)]^h\,|v_\ell|^2.\tag{39i}
$$

For displacement $(U,V,W)$ use $h=(0,1,1)$. For gradients $(U,V,W,E,F,G)$ use $(1,2,2,0,1,1)$ and for gravity $(P,Q)$ use $(1,0)$. All source columns within one group $\mathcal C$ share a choice. Apply (38) to each residual $e=a-b$ and compare two nested degree windows, omitting zero norms.

$$
\eta_d=\max\!\left(\eta_*,\sqrt{\sum_{a\in\mathcal C}\frac{\|(t_d-t_d^\prime)\mathcal D_m^d e\|_{m,h}^{\,2}}{\|e\|_{m,h}^{\,2}}}\right),\qquad \eta_*=64\,\epsilon_{64}.\tag{39j}
$$

For full waves with $L\ge12$ the outer window $t_d$ ends at $M_d=L-1-d$ and the inner window $t_d^\prime$ at $\lfloor0.9M_d\rfloor$. Each tapers above four fifths of its endpoint, rounded down, with the same lower edge. The unwindowed denominator uses $m$ through $M_0=L-1$. Use only $d=0$ for an explicit slowness band, $L<12$, or $\eta_0=\eta_*$.

For $q>0$, model independent errors and a common bias using the same scale $E_d$. Minimizing the following conservative proxy selects nonnegative weights. It does not guarantee an error bound.

$$
\underset{\beta_d\ge 0,\;\sum_d\beta_d=1}{\operatorname{minimize}}\quad\sum_{d=0}^2(E_d\beta_d)^2+\left(\sum_{d=0}^2 E_d\beta_d\right)^2,\qquad E_d=\frac{\eta_d}{q^d}.\tag{39k}
$$

Set $r_d=q^d/\eta_d$ and $T=\sum E_d\beta_d$. The Karush–Kuhn–Tucker conditions for active orders give $E_d^2\beta_d+E_dT=\lambda$ with a common multiplier. Inactive orders satisfy $E_dT\ge\lambda$. Substituting $\tau=T/\lambda$ and normalizing gives

$$
\begin{aligned}\tau&=\frac{\sum_{d\in\mathcal A}r_d}{1+|\mathcal A|},\qquad \mathcal A=\{d:r_d>\tau\},\\ \beta_d&=\frac{r_d(r_d-\tau)_+}{Z},\qquad Z=\sum_i r_i(r_i-\tau)_+.\end{aligned}\tag{39l}
$$

Starting with $\tau=0$, visit $r_d$ in descending order. Include each $r_d>\tau$ and update $\tau$ by (39l). Stop at the first failure. Let $N_d$ be the numerator of (39) for the residual. Substitute (39l) in $R_m+\sum_d\beta_d N_d/q^d$ and cancel $q^d$ before evaluation.

$$
\widehat S=R_m+\sum_{d=0}^2\frac{(r_d-\tau)_+}{\eta_d Z}\,N_d,\qquad (v)_+=\max(v,0).\tag{39m}
$$

At $q=0$ only $r_0$ is positive. Often one order suffices. The dominant order maximizes $r_d$. For fixed spectra the weights are continuous when the active set changes, but their derivatives can jump.

#### Stress recovery and rotation

Let $D_{ij}=(\nabla{\bf u})_{ij}$ with displacement by row and derivative by column. Differentiate the spherical basis as well as its coefficients and use the traction identities of Section 2 for radial derivatives.

$$
D=\begin{pmatrix}u_{r,r}&(u_{r,\theta}-u_\theta)/r&(u_{r,\phi}/\sin\theta-u_\phi)/r\\u_{\theta,r}&(u_{\theta,\theta}+u_r)/r&(u_{\theta,\phi}/\sin\theta-u_\phi\cot\theta)/r\\u_{\phi,r}&u_{\phi,\theta}/r&(u_{\phi,\phi}/\sin\theta+u_r+u_\theta\cot\theta)/r\end{pmatrix}.\tag{40}
$$

$$
\epsilon=(D+D^T)/2,\quad {\boldsymbol\Omega}=\tfrac12\nabla\times{\bf u},\qquad \sigma=\lambda_j\operatorname{tr}(\epsilon)I+2\mu_j\epsilon .\tag{41}
$$

Let $b$ denote the propagation angle computed from the back azimuth. Reorder to $(\theta,\phi,r)$ and rotate to east, north and up. Transform both tensor indices.

$$
R_b=\begin{pmatrix}\sin b&\cos b&0\\-\cos b&\sin b&0\\0&0&1\end{pmatrix},\quad u_{\rm ENU}=R_bu,\quad \sigma_{\rm ENU}=R_b\sigma R_b^T .\tag{42}
$$

The six components are ee, en, ez, nn, nz, zz. Stress is in Pa. Shear strain is tensorial. Material properties come from the top of the receiver layer, on the deeper side of a material discontinuity.

(qssp-axis)=

#### A common frame at zero distance

Near the axis $a=\operatorname{atan2}(E,-N)$ and $b=\operatorname{atan2}(-E',N')$ with primed projections from receiver to source. At $\Delta=0$ the azimuth is undefined. At equal longitudes both full and compact bases use the northward limit at each end.

$$
a=b=\pi,\qquad (u_E,u_N,u_U)=(-u_\phi,u_\theta,u_r).\tag{42a}
$$

At either pole, different longitudes imply a relative frame rotation. Reversing one frame reverses horizontal vectors and $EU,NU$ shears. From (37b) and (40), the horizontal displacement and gradient kernels on the axis, before weighting, are

$$
\begin{aligned}m=1:\quad &U_T=(V+W)A(1),\quad U_P=-U_T,\\ m=2:\quad &D_{\theta\theta}=-D_{\phi\phi}=D_{\theta\phi}=D_{\phi\theta}=\frac{2(V-W)B(1)}{r_j}.\end{aligned}\tag{42b}
$$

Use $w_4,w_5$ for $U_T$, $w_7,w_8$ for $U_P$, $w_6$ for the diagonal pair and $w_9$ for the shears. Thus $\Omega_Z=0$. A finite sum at coincident points does not remove the point-source singularity.

(qssp-synthesis)=
## Source windows, finite faults and independent traces

### 11  Wavelets, gravity and inverse transform

Set $s=\mathrm i\omega$ and $x=(f+\mathrm i f_i)\tau$. Integrate $w(t)=2\sin^2(\pi t/\tau)/\tau$ over $[0,\tau]$. Expanding the cosine into two exponentials and combining the three denominators gives `swavelet.f`.

$$
W_0(x)=\int_0^\tau w(t)e^{-st}\,dt=\frac{\mathrm i(e^{-2\pi\mathrm i x}-1)}{2\pi x(1-x^2)},\qquad W_0(0)=1,\quad W_0(1)=-1/2.\tag{43}
$$

A positive wavelet index $p$ uses the Brune response $W_p=(1+s\tau)^{-p}$. Relative source delay $t_s$ multiplies by $e^{-s t_s}$ and forces acquire another factor $s$. For a source disk of radius $a$ put $x_a=\cos(a/r_s)$.

$$
D_0=1,\quad D_1=(3+x_a)/4,\qquad D_\ell=\frac{(2\ell-1)x_a D_{\ell-1}+(4-\ell)D_{\ell-2}}{\ell+3}.\tag{44}
$$

Gravity follows from the potential gradient. With free-air gradient $\Gamma$, let $u_z,g_z$ denote the native spectral channels before inversion. The gravimeter accounts for elevation change and inertial acceleration.

$$
\Gamma=-2g/r_j+4\pi G_N\rho_{\rm above},\qquad M_g=(-g_z+\Gamma u_z)/s+s u_z .\tag{45}
$$

For $A_k$ including wavelet, harmonic sum and instrument filtering, `transfs2t.f` applies $e^{s_k t_{\rm red}}$, extends by conjugate symmetry and zeros the Nyquist term. The real time sequence is

$$
v_n=\Delta f\,e^{-2\pi f_i n\Delta t}\operatorname{Re}\sum_{k=0}^{N-1}\tilde A_k\,e^{2\pi\mathrm i kn/N}.\tag{46}
$$

Linear interpolation at $(j+1)d$ with end clamping gives $v_j^*$. Starting at output row $j=0$, the modes integrate, emit directly or backward difference.

$$
u_j=d\sum_{h=0}^{j-1}v_h^*,\qquad \dot u_j=v_j^*,\qquad \ddot u_j=(v_j^*-v_{j-1}^*)/d,\quad v_{-1}^*=v_0^* .\tag{47}
$$

Time reduction is already in the phase. Native time labels begin at the earliest origin. The Python reader accounts for reduction, so avoid a second shift.

(qssp-finite)=

#### 11.1  Axisymmetric source windows

On the source sphere of radius $r_s$, let $t=\cos\gamma$ with angular offset $\gamma$. Normalize the density per solid angle by $2\pi\int_{-1}^1 K(t)\,dt=1$. Rotate the pole to the source. Azimuthal integration keeps only the zonal harmonic. Rotating back gives the same multiplier for every order of degree $\ell$ by the addition theorem,

$$
D_\ell=2\pi\int_{-1}^1 K(t)P_\ell(t)\,dt,\qquad D_0=1.
$$

For a point $D_\ell=1$. The existing `DISK` is a tapered spherical cap of arc radius $a$. With $x=\cos(a/r_s)$, put $K(t)=3\max(t-x,0)^2/[2\pi(1-x)^3]$. Direct integration gives $D_1=(3+x)/4$. Multiply $(P_\ell-P_{\ell-2})'=(2\ell-1)P_{\ell-1}$ by $(t-x)^3$ and integrate from $x$ to $1$. Both boundary terms vanish. Substitution of $(2\ell-1)tP_{\ell-1}=\ell P_\ell+(\ell-1)P_{\ell-2}$ gives

$$
-3(D_\ell-D_{\ell-2})=\ell D_\ell+(\ell-1)D_{\ell-2}-(2\ell-1)xD_{\ell-1}.
$$

Rearranging gives (44). For `GAUSSIAN` solve $\partial_q K=\Delta_{S_{r_s}}K$ with a unit point as initial data. The eigenvalue of the surface Laplacian is $-\ell(\ell+1)/r_s^2$, so $D_\ell'(q)=-\ell(\ell+1)D_\ell(q)/r_s^2$ and $D_\ell(0)=1$. The local planar kernel $\exp[-d^2/(4q)]/(4\pi q)$ in distance $d$ has variance $2q$ in each tangent direction. Taking $q=a^2/2$ gives the spherical heat kernel

$$
D_\ell=\exp\!\left[-\frac{\ell(\ell+1)}{2}\left(\frac a{r_s}\right)^2\right].
$$

Here $a$ is the small-angle standard deviation along either tangent axis. The Gaussian has no finite edge. Both windows tend to a point at fixed degree as $a\to0$. `qp_source_window` in `qpalloc.f` supplies the same multipliers to the adaptive error estimate in `qpgrnspec.f` and the synthesis in `qpwvint.f`. Only the latter modifies the spectrum being summed. The stored coefficients are unweighted, but the chosen degree range may depend on the window. A positive size disables the same-depth point-source tail correction.

#### 11.2  Rupture on a rectangular fault

Let $\phi$ be clockwise strike from north, $\delta$ dip to the right and $\lambda$ rake, positive toward updip. In north–east–down coordinates define strike, downdip, upward normal and slip directions by

$$
\begin{aligned}
\mathbf p&=(\cos\phi,\sin\phi,0),\\
\mathbf b&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf b\times\mathbf p,\qquad
\mathbf l=\cos\lambda\,\mathbf p-\sin\lambda\,\mathbf b .
\end{aligned}
$$

For a shear dislocation of slip $D$ in an isotropic medium, the isotropic part of $C_{ijkl}D l_k n_l$ vanishes because $\mathbf l\cdot\mathbf n=0$. Thus $d\mathbf M=\mu D(\mathbf l\otimes\mathbf n+\mathbf n\otimes\mathbf l)dA$. In (32) use $T(N,E,D)=(-D,-N,E)$ to express $\mathbf H=T(\mathbf l\otimes\mathbf n+\mathbf n\otimes\mathbf l)T^{\mathsf{T}}$ in up–south–east components. `moments.f` evaluates these six entries. For any linear observable $\alpha$, let $\mathcal G_{\alpha k}$ be its degree-summed response to unit tensor entry $k$ at position $\mathbf x$. With $s=2\pi(-f_i+\mathrm i f)$, the retarded area integral is

$$
Y_\alpha(s)=\int_A \mu D \,W(s)\,e^{-s(t-t_*)}
\sum_{k=1}^{6} \mathcal G_{\alpha k}(s;\mathbf x)H_k\,dA.
$$

Each quantity under the integral may depend on position. Use the top-edge start as the origin, length $L$ and width $B$. For $i=1,\ldots,n_x$ and $j=1,\ldots,n_y$, the midpoint rule gives $u=(i-\tfrac12)L/n_x$, $v=(j-\tfrac12)B/n_y$ and $\Delta A=LB/(n_xn_y)$. Resolve $u\mathbf p+v\mathbf b=(N,E,\Delta z)$, so $z=z_0+v\sin\delta$. Project the horizontal offset $d=\sqrt{N^2+E^2}$ onto the reference sphere of radius $R$ with the great-circle map

$$
\hat{\mathbf r}=\hat{\mathbf r}_0\cos(d/R)
+\frac{N\hat{\mathbf e}_N+E\hat{\mathbf e}_E}{d}\sin(d/R).
$$

The three unit vectors on the right are evaluated at the origin. For $d=0$ keep the origin. Latitude and longitude follow from the unit vector. This construction preserves the planar fault area weights and uses the same strike and dip in each local geographic frame. For a long or curved rupture, split it into panels. Given a hypocentre $(h_x,h_y)$, speed $V_r$ and extra cell delay $\Delta t_c$, cell $c=(i,j)$ has

$$
t_c=t_0+\Delta t_c+
\begin{cases}
\sqrt{(u-h_x)^2+(v-h_y)^2}/V_r,&V_r>0,\\
0,&V_r=0,
\end{cases}
\qquad
M_c=M_0\frac{w_c}{\sum_{b\in A}w_b}.
$$

For a prescribed scalar moment $M_0$, choose $w_c=\mu_c D_c\Delta A_c$ or equivalent relative weights. Use Pa, m and m² for absolute moments in N m. Uniform weights distribute moment evenly. If rigidity varies, uniform slip generally requires different weights. The panel conserves $\sum_c M_c=M_0$ even when the cell rakes differ. With $t_*$ the earliest active source time, the midpoint sum becomes

$$
Y_\alpha(s)\simeq\sum_c M_c W_c(s)e^{-s(t_c-t_*)}
\sum_{k=1}^{6}\mathcal G_{\alpha k}(s;\mathbf x_c)H_{ck}.
$$

`qpfault.f` expands the cells before `qpgetinp.f` groups them by depth. `qpwvint.f` reuses each depth's radial solutions for all cells in that row and applies the phases and wavelets. A zero radius gives point quadrature. Selecting a cap or Gaussian also smooths each active cell at that depth. Refine the grid in both directions and compare waveforms. Increase the time window to include the latest rupture and the arrivals of interest. Subdivision alone cannot regularize a point exactly coincident with a receiver.

(qssp-symmetry)=

### 12  Meridional symmetry and independent traces

The source at zero latitude and longitude and stations on the reference meridian are invariant under reflection. In east, north, up coordinates let $J$ reflect east. In a spherical model, the vector, axial vector and tensor responses obey

$$
\begin{aligned} J&=\operatorname{diag}(-1,1,1),\quad M'=JMJ^T,\\ G_v(M')&=JG_v(M),\quad G_a(M')=-JG_a(M),\\ G_s(M')&=JG_s(M)J^T .\end{aligned}\tag{52}
$$

Let $A,B,C,D,E,F$ denote responses to rr, tt, pp, rt, rp and tp unit moments for a given component. The first four sources are even and the last two are odd. An opposite-parity response equals its negative and therefore vanishes. For each observable the independent trace count is

$$
K=4n_{\rm even}+2n_{\rm odd}.\tag{53}
$$

```text
Observable                    Even           Odd       Full    K
disp, velo, acce, gravitation Z N            E           18   10
strain, stress, their rates   EE NN NZ ZZ    EN EZ       36   20
rota, rota_rate               E              N Z         18    8
gravimeter                    scalar         -            6    4
```

In north, east, down coordinates rotate the moment into the reference frame with $m=Q^TMQ$, where $Q$ rotates about down through azimuth $\alpha$. Separate the horizontal mean from its difference.

$$
\begin{aligned}p&=\operatorname{tr}(m)/3,\quad c=m_{dd}-p,\quad h=(m_{nn}-m_{ee})/2,\\ m_{nn}&=p-c/2+h,\quad m_{ee}=p-c/2-h .\end{aligned}\tag{54}
$$

Substitution gives EX, SS, DS and CLVD on even components and SS and DS on odd ones. Transverse is $T=-E_{\rm east}$. Off-diagonal terms carry no extra factor of two.

$$
\begin{aligned} y_+&=p(A+B+C)+h(B-C)+(-m_{nd})(-D)\\ &\quad+c[A-(B+C)/2],\\ y_-&=(-m_{ne})F+(-m_{ed})E .\end{aligned}\tag{55}
$$

(qssp-gravity)=
## Gravity in a shell of linearly varying density

Let $b$ be the inner radius of a sublayer, $r>b$ a Runge–Kutta sampling radius or the outer boundary, and $\rho_b=\rho(b)$. For solids and liquids in the linear-density region,

$$
\rho(s)=\rho_b+d(s-b),\quad d=\frac{\rho(r)-\rho_b}{r-b},\qquad \Delta M=4\pi\int_b^r s^2\rho(s)\,ds .\tag{57}
$$

The integrand is cubic. Simpson’s rule is exact. Substituting the midpoint density $[\rho_b+\rho(r)]/2$ and collecting the two endpoint weights gives

$$
\Delta M=\frac{\pi(r-b)}{3}\left\{\rho_b\left[(b+r)^2+2b^2\right]+\rho(r)\left[(b+r)^2+2r^2\right]\right\}.\tag{58}
$$

`qplinmass` in `qpalloc.f` uses these positive weights without forming a slope or subtracting two large powers. At $r=b$ the added mass is zero. With constant density it reduces to the mass of a uniform shell. For $r>b$ the gravity and volume average follow from

$$
g(r)=\frac{b^2g(b)+G_N\Delta M}{r^2},\qquad \bar\rho=\frac{3\Delta M}{4\pi(r-b)(r^2+rb+b^2)} .\tag{59}
$$

The former positive-degree solid and liquid matrices used $\rho(r)-db$ as the intercept in place of $\rho_b-db$. This shifted density throughout the interval by $\rho(r)-\rho_b$ and introduced the signed mass error

$$
\Delta M_{\rm old}-\Delta M=\frac{4\pi}{3}\,[\rho(r)-\rho_b]\,(r^3-b^3).\tag{60}
$$

`qpsublayer.f` now uses (58) for both interface sweeps and the shell average. `qpdifmats.f`, `qpdifmatl.f` and `qpdifmat0.f` apply it up to each sampling radius. Density may jump at an interface while enclosed mass and gravity remain continuous. The exponential atmosphere keeps its separate law.

Recover gravity from the entries of the three matrices and compare it with the integrated density polynomial. Check increasing, decreasing and constant densities, a thin shell and a central layer.

(qssp-code)=
## Equations, routines and references

### B1  Code from model input to source matching

Input and layering. `qpmain.f` calls `qpgetinp.f` to read the model and controls. `qpalloc.f` holds shared state, including the depth count `ndepth`, frequency count `nf` and selectors. Equations (1)–(3) define radii and the spectral grid. `qpsublayer.f` inserts source and receiver interfaces, sets `lygrn` and `rec_layer` and computes interface gravity from enclosed mass. See {ref}`(51) <qssp-grid>` for interpolation. `qpqmodel.f` updates the complex material parameters in (4) and (5).

Degree control. After layering, `qpmain.f` calls `qpharmonics` in `qpgetinp.f` for (31a)–(31d) and (31j). In `qpgrnspec.f`, `reserve_radial` provides workspace, `convert_spectra` forms the source columns, and `qp_trial_error` checks (31e)–(31i) before any extension by (31k). Even a spectra-only run tests all eight variables. Section 10 describes the separate choice of summation order in `qpwvint.f`.

Radial solutions. Within the frequency and degree loops `qpgrnspec.f` selects the propagation interval using (27)–(31). `qpdecay.f` evaluates the analytic decay integral. Equation (16) selects or blends spheroidal responses from `qppsvkern.f` and `qppsvkerng.f`. The toroidal branch `qpshkern.f` uses `qptmat.f` and `qptprop.f` for (10), (15) and (24).

Uncoupled spheroidal branch. `spbjh.f` evaluates spherical Bessel quantities. `qpsmat.f`, `qpsmatc.f` and `qpsmat0.f` form basis matrices for solids, fluids and degree zero. `qpsprop.f` and `qpsprop0.f` advance the bases. In `qpsprop.f` the routine `rebase` applies the same change of basis to saved receiver columns as to the columns advancing towards the source, as in (17)–(21).

Self-gravity. `qpspropg.f` and `qpspropg0.f` call the fourth-order Runge–Kutta integrator `ruku.f`. The matrices in `qpdifmats.f`, `qpdifmatl.f` and `qpdifmat0.f` implement the six solid equations (12), the four fluid equations (14) and the three degree-zero equations. At a fluid-to-solid transition (13) restores normal traction and a new column permits tangential slip. Equations (22)–(26) describe removal of scaling, the jump solve with `cdsvd500.f` and receiver recovery.

Effective buoyancy. `qpdifmatl.f` sets `cn2rr` to zero for the isothermal option or `ly>=lyos`. For other atmospheric layers it checks stability and applies frequency corrections. Equation (A17) precedes these adjustments.

Linear-density layers. `qplinmass` implements (57)–(59) for interface gravity and the three ODE matrices. Equation (60) gives the former intercept error.

### B2  Code from spectra to time series

Spectral files. `qpmain.f` calls `qpgrnspec.f` once for each source depth selected for recomputation. At the current frequency `pgrid` and `tgrid` hold unit-jump responses for the degrees and receiver depths. Equations (32) and (33) combine them into six source channels. Each depth gets eight sequential unformatted Fortran files U, V, W, E, F, G, P and Q. W and G store only channels 4–6. Equation {ref}`(49) <qssp-storage>` estimates array and spectrum sizes.

Depth selection and synthesis. `qpselectdepth.f` selects the receiver layer, file prefixes and free-air gradient in (45). With active stations and observables, `qpmain.f` calls `qpwvint.f` and `qpfftinv.f` at each depth. `qpwvint.f` reads the required spectra and uses `disazi_near` in `disazi.f` at both ends of the path. On an extended meridional profile the latitude field records angular distance along the profile. For equal longitudes, the code reduces the latitude difference to $[-180^\circ,180^\circ]$ and uses its sign to set the direction along the profile. This keeps the axis consistent across $90^\circ$ and avoids spurious sign reversals in along-profile displacement and vertical shear stress. Equations (34)–(37) define the source weights and harmonic sum. `legendre.f` supplies angular functions and `taper.f` sets the degree taper. Equations (38)–(42) cover summation, gradients, stress and rotation. The solver combines the spectra of the elementary sources before projection onto the moment tensors and rotation.

In `qpwvint.f`, `direct_angular` uses (37b) for $d=0$, while `diff_angular` evaluates shifted coefficients for $d=1,2$. Before angular shifts, `prepare_reference` and `fit_reference` subtract accepted reference terms from the primitive spectra using (39b) and (39h). The difference recurrences still act on the angular coefficients, including the derivative shifts. The routines `assess_tail` and `tail_power` evaluate (39i)–(39j). For each source and receiver pair `choose_orders` applies (39k)–(39m) and `restore_reference` adds the analytic kernels (39c)–(39g).

At equal radii, `qp_plane_basis`, `qp_plane_fit` and `qp_plane_subtract` in `qpalloc.f` construct (39h3)–(39h4), check it on withheld degrees and form the residual. In `qpwvint.f`, `restore_reference` and `restore_inverse` sum the nonnegative and negative powers in (39h5). `project_reference` applies angular derivatives. Coincident pairs are evaluated separately. `qp_hankel_psv` in `qpstart6a.f` and the SH branch in `qpstart2t.f` evaluate Hankel ratios only for radiation boundaries that need them. They cache the computed degree range per layer and wave type until the next trial or frequency.

Compact basis. In `qpgetinp.f` the basis modes 0, 1 and 2 set `nbasis` to 1, 6 and 4 respectively. Mode 2 sets `compact_basis` and requires the reference geometry in [Section 12](#qssp-symmetry). Reflection symmetry in (52)–(55) lets `qpwvint.f` store odd components of tp and rp in slots 2 and 3 respectively. In `qpfftinv.f` the routine `emit` selects the slot for each of the six RTP labels and skips symmetry zeros. The source spectra are unchanged.

Time series. `swavelet.f` and `brunewvlet.f` supply the source functions in and after (43). `qpwvint.f` applies the source window from Section 11.1 during synthesis. `qpfftinv.f` forms the gravimeter response and applies the selected filters. `transfs2t.f` applies the reduction-time phase, calls `four1w.f`, interpolates and writes text or binary traces with the selected integration or differencing. See (45)–(47).

Python interface. `create_qssp2027.py` writes inputs, validates traces and places them in the library. `_qssp2027.py` selects independent traces and changes basis. `read_qssp2027.py` locates binary records using {ref}`(48) <qssp-storage>` and synthesizes a moment tensor using (54) and (55). Equation {ref}`(56) <qssp-compact>` estimates waveform storage and {ref}`(50) <qssp-checks>` defines the comparison errors. Standalone runs need no Python.

### Methods and references

QSSP2027 builds on Rongjiang Wang’s QSSP 2024. The reference fit and order selection in (39b)–(39m) are numerical choices in this version. The papers below describe the underlying methods.

[Wang and Wang (2007), GJI 170, 239–248, eqs. (3), (16)–(20), (24)–(27), Sections 4.3 and 5](https://doi.org/10.1111/j.1365-246X.2007.03385.x)

[Wang et al. (2017), GJI 210, 1739–1764, Section 3.3, eqs. (32)–(34)](https://doi.org/10.1093/gji/ggx259)
