# EDSTAT2027 mathematical derivation

The same static equilibrium equation governs the two layered solutions. SHEAR tabulates the response to unit potency. FULL uses unit moment and unit force instead. For a homogeneous half-space the OKADA solution integrates the dislocation analytically.

[User guide](edstat2027.md) · [Fortran source](https://github.com/Zhou-Jiangcheng/edstat2027) · [Finite-fault synthesis](finite-fault.md)

[Layered propagation](#edstat-kernels) → [Moments and forces](#edstat-full) → [Shear dislocations](#edstat-shear) → [Analytical solution](#edstat-okada) → [Code and checks](#edstat-code)

(edstat-kernels)=
## Static equilibrium and SHEAR Green functions

SHEAR tabulates the static deformation caused by a point dislocation. Fix the receiver depth $z_r$. For each source depth $z_s$ and horizontal distance $r$, three tables store the radial functions needed for any shear dislocation. [Shear synthesis](#edstat-shear) supplies the azimuthal factors, interpolates in $(r,z_s)$ and sums the contributions of fault elements.

The derivation follows [Wang, Lorenzo-Martín & Roth (2003)](https://doi.org/10.1016/S0098-3004%2802%2900111-5), Sections 2–3 and Appendices A–B. The signs, integration weights and file layout below refer to the code in `fortran_src_codes/edstat2027_src`.

### 1. Static equilibrium in a layered half-space

Use a right-handed frame with $x$ north, $y$ east and $z$ down. The surface is $z=0$. Measure $\theta$ from north towards east. The horizontal position relative to the source is $(r\cos\theta,r\sin\theta)$. The transverse unit vector points towards increasing $\theta$.

Balance of linear momentum in a volume $\Omega$ gives

$$
\int_\Omega \rho\ddot u_i\,dV
=\int_{\partial\Omega}\sigma_{ij}n_j\,dS
+\int_\Omega f_i\,dV .
$$

Apply the divergence theorem and set the acceleration to zero. Angular momentum balance makes $\sigma$ symmetric. For small displacements in an isotropic elastic layer, the strain and stress increments obey

$$
\begin{aligned}
\partial_j\sigma_{ij}+f_i&=0,\\
\varepsilon_{ij}&=\tfrac12(\partial_i u_j+\partial_j u_i),\\
\sigma_{ij}&=\lambda\varepsilon_{kk}\delta_{ij}
                  +2\mu\varepsilon_{ij},\\
\mu&=\rho v_s^2,\qquad L=\lambda+2\mu=\rho v_p^2 .
\end{aligned}
$$

Repeated Cartesian indices are summed. The shear strains are tensor components. Within each homogeneous layer substitution gives the static Navier equation

$$
\mu\nabla^2\mathbf u+
(\lambda+\mu)\nabla(\nabla\cdot\mathbf u)=-\mathbf f .
$$

The bundled solver sets `g0=0`. Density enters through the elastic moduli. Away from the source, displacement and traction $\mathbf t=\boldsymbol\sigma\mathbf e_z$ are continuous across welded interfaces. The surface is traction free, and the field decays with depth in the lower half-space.

#### From the model to homogeneous layers

Use SI units in SHEAR. Two model rows at the same depth specify an interface. Across a finite interval each $p\in\{\rho,v_p,v_s\}$ varies linearly between its endpoint values. `edgsublay.f` samples the midpoint of each of $N$ equal sublayers, with

$$
N=\max\left(1,\operatorname{nint}\left[
 \max_p\frac{2|p_2-p_1|}{0.05(p_2+p_1)}
\right]\right).
$$

Here $\operatorname{nint}$ rounds to the nearest integer. The final layer extends to infinity. `edglayer.f` inserts $z_s$ and $z_r$ into the sorted interface depths and removes duplicates. At an exact interface the material index `nno` selects the layer below. `edbuild.f` replaces nonpositive $v_s$ by $0.01v_p$, so such an input represents a weak elastic solid.

### 2. Horizontal transform and azimuthal order

Let $k>0$ be the horizontal wavenumber, $q=kr$ and $\nabla_h=(\partial_x,\partial_y,0)$. SHEAR uses two real azimuthal factors $A$ and $B$. Write $c$ for `ics` and $m$ for `ms`.

| Table | Source tensor divided by its amplitude | $m$ | $c$ | $A$ | $B$ |
| --- | --- | --- | --- | --- | --- |
| `.ss` | $M_{xy}/M=M_{yx}/M=1$ | 2 | $-1$ | $\sin 2\theta$ | $\cos 2\theta$ |
| `.ds` | $M_{xz}/M=M_{zx}/M=1$ | 1 | $+1$ | $\cos\theta$ | $\sin\theta$ |
| `.cl` | $\operatorname{diag}(-1/2,-1/2,1)$ | 0 | $+1$ | $1$ | $0$ |

Unlisted entries vanish. $A'=-cmB$ and $B'=cmA$, with primes here denoting angular derivatives. Put $\Phi=J_m(q)A$ and $\Psi=J_m(q)B$. The Bessel equation gives

$$
\nabla_h^2\Phi=-k^2\Phi,\qquad
\nabla_h^2\Psi=-k^2\Psi .
$$

Resolve vertical, horizontal longitudinal and horizontal transverse motion on the vector harmonics

$$
\mathbf Z=\mathbf e_z\Phi,\qquad
\mathbf R=\frac{\nabla_h\Phi}{k},\qquad
\mathbf T=\frac{\nabla_h\Psi\times\mathbf e_z}{k}.
$$

$$
\begin{aligned}
\nabla_h\cdot\mathbf R&=-k\Phi,&
\nabla_h\cdot\mathbf T&=0,\\
(\nabla_h\times\mathbf R)_z&=0,&
(\nabla_h\times\mathbf T)_z&=k\Psi .
\end{aligned}
$$

The radial closure relation and angular norm are

$$
\begin{aligned}
\int_0^\infty J_m(kr)J_m(k'r)r\,dr
 &=\frac{\delta(k-k')}{k},\\
N_m=\int_0^{2\pi} A^2\,d\theta&=\pi(1+\delta_{m0}).
\end{aligned}
$$

The same norm holds for $B$ when $m>0$. Integration by parts gives the same closure for $\mathbf R$ and $\mathbf T$ as for $\mathbf Z$. Longitudinal and transverse harmonics are orthogonal because $\nabla_h\cdot\mathbf T=0$. For example,

$$
V(k,z)=\frac{1}{N_m}\int_{\mathbb R^2}
\mathbf u\cdot\mathbf R\,dx\,dy .
$$

Project the other components in the same way. For one source type the inverse transforms are

$$
\begin{aligned}
\mathbf u&=\int_0^\infty(U\mathbf Z+V\mathbf R+W\mathbf T)\,k\,dk,\\
\mathbf t&=\int_0^\infty(E\mathbf Z+F\mathbf R+G\mathbf T)\,k\,dk .
\end{aligned}
$$

For $m=0$, omit $\mathbf T$ and set $W=G=0$. This convention puts the angular normalization in the source jump and the factor $k$ in the integration measure.

(edstat-systems)=

### 3. From equilibrium to the two first-order systems

Work with one $k$ away from the source and use a prime for $\partial_z$. The dilatation amplitude is $\Theta=U'-kV$. Taking the vertical and horizontal components of traction gives

$$
\begin{aligned}
E&=\lambda\Theta+2\mu U'=LU'-\lambda kV,\\
F&=\mu(V'+kU),\qquad G=\mu W'.
\end{aligned}
$$

Vertical force balance gives $E'=kF$. In the horizontal plane the divergence of the horizontal stress block is

$$
\begin{aligned}
\nabla_h\cdot\boldsymbol\sigma_{hh}
 &=\lambda\nabla_h(\nabla\cdot\mathbf u)
   +\mu\nabla_h^2\mathbf u_h\\
 &\quad+\mu\nabla_h(\nabla_h\cdot\mathbf u_h).
\end{aligned}
$$

The coefficients of $\mathbf R$ and $\mathbf T$ are $\lambda k\Theta-2\mu k^2V$ and $-\mu k^2W$. Their negatives give $F'$ and $G'$. Eliminate $\Theta=(E-2\mu kV)/L$ and set $K=\lambda+\mu$. The two independent systems are

$$
\begin{aligned}
\mathbf y&=(U,E,V,F)^{\mathsf T},\quad
\mathbf y'=\mathsf A\mathbf y,\\
\mathsf A&=
\begin{pmatrix}
0&1/L&\lambda k/L&0\\
0&0&0&k\\
-k&0&0&1/\mu\\
0&-\lambda k/L&4\mu Kk^2/L&0
\end{pmatrix}.
\end{aligned}
$$

$$
\begin{aligned}
\mathbf w&=(W,G)^{\mathsf T},\quad
\mathbf w'=\mathsf B\mathbf w,\\
\mathsf B&=
\begin{pmatrix}
0&1/\mu\\
\mu k^2&0
\end{pmatrix}.
\end{aligned}
$$

SHEAR retains the seismic names P–SV and SH for these static systems. `edgkern.f` returns `y(1:6)` in the order $(U,E,V,F,W,G)$.

### 4. Point moment and source-plane jumps

A shear dislocation with slip $D$, area $\Delta A$, unit slip direction $\mathbf s$ and unit normal $\mathbf n$ has $\mathbf s\cdot\mathbf n=0$. Its symmetric imposed strain integrated over the source volume is $D\Delta A(s_i n_j+n_i s_j)/2$. Contracting with the source elasticity tensor gives

$$
M_{ij}=M(s_i n_j+n_i s_j),\qquad M=\mu_s D\Delta A .
$$

The subscript $s$ denotes the source layer. Write $\delta_h=\delta(x)\delta(y)$ and $\delta_s=\delta(z-z_s)$. A concentrated stress release $M_{ij}\delta_h\delta_s$ is equivalent to the body force $f_i=-M_{ij}\partial_j(\delta_h\delta_s)$. This fixes the sign in equilibrium.

#### Jump in physical space

Use **upper minus lower**, $[v]=v(z_s^-)-v(z_s^+)$. A discontinuity contributes $-[u_i]\delta_s$ to $\partial_z u_i$. Write the elastic stress as a regular part plus $S_{ij}\delta_s$. Then, for horizontal indices $a,b$,

$$
\begin{aligned}
S_{zz}&=-L_s[u_z],\quad S_{az}=-\mu_s[u_a],\\
S_{ab}&=-\lambda_s[u_z]\delta_{ab}.
\end{aligned}
$$

Equate the coefficients of $\delta_s'$ and $\delta_s$ in $\partial_j\sigma_{ij}=M_{ij}\partial_j(\delta_h\delta_s)$. This gives, successively,

$$
S_{iz}=M_{iz}\delta_h,\qquad
-[t_i]+\partial_a S_{ia}=M_{ia}\partial_a\delta_h .
$$

Here $[t_i]$ uses the regular tractions on either side. Symmetry gives $[t_z]=0$. The remaining source terms are

$$
\begin{aligned}
[u_z]&=-\frac{M_{zz}}{L_s}\delta_h,\qquad
[u_a]=-\frac{M_{az}}{\mu_s}\delta_h,\\
[t_a]&=\left(\frac{\lambda_s M_{zz}}{L_s}\delta_{ab}
                  -M_{ab}\right)\partial_b\delta_h .
\end{aligned}
$$

#### Projection onto the three harmonics

Use $\langle\delta_h,g\rangle=g(0)$ and $\langle\partial_a\delta_h,g\rangle=-\partial_a g(0)$. The leading powers $J_0(q)=1-q^2/4+\cdots$, $J_1(q)=q/2+\cdots$ and $J_2(q)=q^2/8+\cdots$ suffice. Define $C=M/(2\pi)$.

**Strike slip, `.ss`.** Near the axis $\Phi\simeq k^2xy/4$ and $\Psi\simeq k^2(x^2-y^2)/8$. Thus $\mathbf R_h\simeq k(y,x)/4$ and $\mathbf T_h\simeq-\mathbf R_h$. Projecting $-M(\partial_y,\partial_x)\delta_h$ gives

$$
[F]=\frac{M}{\pi}(\partial_y R_x+\partial_x R_y)_{r=0}
=kC,\qquad [G]=-kC .
$$

**Dip slip, `.ds`.** Now $\Phi\simeq kx/2$ and $\Psi\simeq ky/2$. Both horizontal test vectors at the origin are $\mathbf e_x/2$. The displacement jump gives

$$
[V]=[W]=-C/\mu_s .
$$

**Vertical compensated linear vector dipole, `.cl`.** Here $M_{zz}=M$, $M_{xx}=M_{yy}=-M/2$. Since $\Phi(0)=1$ and $\nabla_h\cdot\mathbf R(0)=-k$, projection with $N_0=2\pi$ gives

$$
\begin{aligned}
[U]&=-C/L_s,\\
[F]&=kC\left(\frac{\lambda_s}{L_s}+\frac12\right)
=\frac{kC}{2}\left(3-\frac{4\mu_s}{L_s}\right).
\end{aligned}
$$

Every unlisted jump is zero. These six entries are `sfct(i)` multiplied by $k$ raised to the integer power `kpower(i)` in `edgmoment.f`. `edbuild.f` sets the numerical amplitude to $\mu_s$ for all three tables, corresponding to $D\Delta A=1\,\mathrm{m^3}$ for shear slip. For `.cl` the amplitude specifies $M_{zz}$ directly.

### 5. Layer matrices and stable propagation

Let $h$ be signed depth measured from the entry face of one homogeneous layer. Substitute $\mathbf y=\mathbf a e^{ph}$ and $\mathbf w=\mathbf b e^{ph}$ into the systems in Section 3. The characteristic equations are

$$
\det(pI-\mathsf A)=(p^2-k^2)^2,\qquad
\det(pI-\mathsf B)=p^2-k^2 .
$$

For SH, $W''=k^2W$ and $G=\mu W'$. Set $x_h=kh$ and $s_h=\sinh(x_h)/x_h$. Then

$$
\mathsf H_{\rm SH}(h)=
\begin{pmatrix}
\cosh x_h & h s_h/\mu\\
\mu k^2h s_h & \cosh x_h
\end{pmatrix}.
$$

Each P–SV root has only one independent eigenvector. Substitution of $(\mathbf a+h\mathbf b)e^{ph}$ gives $(\mathsf A-pI)\mathbf b=0$ and $(\mathsf A-pI)\mathbf a=\mathbf b$. With $\eta=\mu/K$ and $\alpha=2\mu k$, one choice of eigenvectors and generalized solutions is

$$
\begin{aligned}
\ell_\pm&=(\pm1,\alpha,1,\pm\alpha)^{\mathsf T},\\
d_\pm&=(1+2\eta,\ \pm\alpha(1+\eta),\ 0,\ \alpha\eta)^{\mathsf T},\\
\mathsf L(h)&=(\ell_+,\ell_-,d_+-x_h\ell_+,d_--x_h\ell_-).
\end{aligned}
$$

In particular $(\mathsf A\mp kI)d_\pm=-k\ell_\pm$. The four columns multiplied by their respective exponentials form a fundamental matrix. Eliminate the constant coefficients at $h=0$ to obtain

$$
\begin{aligned}
\mathsf D(h)&=\operatorname{diag}
(e^{x_h},e^{-x_h},e^{x_h},e^{-x_h}),\\
\mathbf y(h)&=\mathsf H(h)\mathbf y(0),\\
\mathsf H(h)&=\mathsf L(h)\mathsf D(h)\mathsf L(0)^{-1}
=e^{h\mathsf A}.
\end{aligned}
$$

`edgmatrix.f` and `edgmatinv.f` provide $\mathsf L$ and its inverse. Propagation upwards uses $h<0$ and has the same traction convention.

#### Small wavenumber times thickness

For $|x_h|\le10^{-3}$, `edgpsv.f` calls `edghask.f` with signed thickness $h$. It evaluates $s_h$ as $1+x_h^2/6+x_h^4/120$, with $s_h=1$ at $x_h=0$.

The P–SV characteristic equation implies $\mathsf N^2=0$ for $\mathsf N=\mathsf A^2-k^2I$. Thus, for $j\ge1$, $(\mathsf A^2)^j$ has just two terms, $k^{2j}I$ and $j k^{2j-2}\mathsf N$. In the state vector $(U,E,V,F)$, $\mathsf A$ couples the pair $(U,F)$ only to $(E,V)$ and vice versa. Odd powers therefore contribute nothing to the entries $H_{14}$, $H_{32}$, $H_{23}$ and $H_{41}$. Summing the even powers and using $K/L=1/(1+\eta)$ gives

$$
\begin{aligned}
\frac{\mathsf H(h)+\mathsf H(-h)}{2}
 &=\cosh(x_h)I+\frac{h^2s_h}{2}\mathsf N,\\
N_{14}=-N_{32}&=\frac{kK}{\mu L},\\
N_{23}=-N_{41}&=\frac{4\mu k^3K}{L},\\
P&=\frac{x_h^2s_h}{1+\eta},\\
H_{14}=-H_{32}&=\frac{x_h h s_h}{2\mu(1+\eta)},\\
H_{23}=-H_{41}&=2\mu kP.
\end{aligned}
$$

$H_{14}$ maps shear traction $F$ to vertical displacement $U$ and has units of m/Pa. For $k>0$ it equals $P/(2\mu k)$. The product $x_h h$ in the implementation avoids division by $k$ and gives the limit $H_{14}=0$ at $k=0$. $H_{23}$ maps horizontal displacement $V$ to normal traction $E$ and has units of Pa/m. Its factor $2\mu k$ multiplies the dimensionless $P$ directly.

**Layer subdivision check.** Within a homogeneous layer, $\mathsf H(h_2)\mathsf H(h_1)=\mathsf H(h_1+h_2)$. Insert a thin sublayer with identical material properties so that one step uses the small-$|kh|$ branch. With the source, receiver and integration settings held fixed, both models should give the same Green functions up to numerical error.

#### Keeping the two P–SV solutions independent

If both columns of a propagated basis accumulate the same dominant growing mode, the source match becomes ill-conditioned. For $|kh|>10^{-3}$, `edgpsv.f` first expresses the two incoming solution columns $Y$ in modal coordinates $C_0=\mathsf L(0)^{-1}Y$. Let $P_g$ select the growing rows, $(1,3)$ downwards and $(2,4)$ upwards. Form

$$
\begin{aligned}
Q&=\frac{\operatorname{adj}(P_g C_0)}
 {\|C_0^{(1)}\|_2\|C_0^{(2)}\|_2},\qquad w=e^{-|kh|},\\
Y_{\rm out}&=\mathsf L(h)\,[w\mathsf D(h)]\,C_0 Q .
\end{aligned}
$$

Here $C_0^{(j)}$ is column $j$ of $C_0$. The adjugate identity makes $P_g C_0 Q$ proportional to the identity. Each new column carries only one growing mode, and $w\mathsf D$ contains only $1$ and $w^2$. A previously saved receiver basis on this branch must also be multiplied on the right by $wQ$ so that it uses the same coefficients as the source basis. For SH the corresponding factor is the scalar $w$.

(edstat-matching)=

### 6. Boundary conditions and source matching

At the free surface $E=F=G=0$. Start the upper P–SV basis with the first and third unit vectors and the SH basis with $(1,0)^{\mathsf T}$. In the bottom solid half-space, static radiation means decay as $z\to\infty$. Start the lower P–SV basis with columns 2 and 4 of $\mathsf L(0)$ and the SH basis with $(1,-\mu k)^{\mathsf T}$.

Propagate each basis to the source and denote the results by $Y_u,Y_l$. For the P–SV jump $\mathbf b=([U],[E],[V],[F])^{\mathsf T}$ solve

$$
\begin{aligned}
\begin{pmatrix}Y_u&-Y_l\end{pmatrix}
\begin{pmatrix}a_u\\a_l\end{pmatrix}&=\mathbf b,\\
\mathbf y(z_r)&=
\begin{cases}
Y_u(z_r)a_u,&z_r\le z_s,\\
Y_l(z_r)a_l,&z_r>z_s .
\end{cases}
\end{aligned}
$$

The SH problem uses the same construction with two rows and right-hand side $([W],[G])^{\mathsf T}$. `gemp.f` solves both linear systems. Equal source and receiver depths select the upper trace of the solution. This choice is distinct from the material index at an interface.

For efficiency, the code accumulates $k|h|$ outwards from the source. Where $\exp(-\sum k|h|)\le10^{-15}$, the remote stack can be replaced by locally decaying solutions. A receiver outside the retained interval contributes zero at this $k$. This attenuation criterion gives no relative error bound for the final integral.

### 7. Recovering the ten radial functions

With $J=J_m(q)$, $D_m=J'_m(q)$ and $P_m=mJ_m(q)/q$, the two horizontal basis vectors have components

$$
\begin{aligned}
(R_r,R_\theta)&=(D_m A,-cP_m B),\\
(T_r,T_\theta)&=(cP_m A,-D_m B).
\end{aligned}
$$

Define $\mathcal I[g]=\int_0^\infty g(k)\,k\,dk$. Hereafter the component symbols denote radial coefficients. Multiply $u_\theta,\sigma_{z\theta},\varepsilon_{\theta z},\varepsilon_{r\theta}$ and the vertical component of curl by $B$ and all other components below by $A$ to recover the field. From Section 2,

$$
\begin{aligned}
u_z&=\mathcal I[UJ],\\
u_r&=\mathcal I[VD_m+cWP_m],\\
u_\theta&=\mathcal I[-cVP_m-WD_m],\\
\sigma_{zz}&=\mathcal I[EJ],\\
\sigma_{zr}&=\mathcal I[FD_m+cGP_m],\\
\sigma_{z\theta}&=\mathcal I[-cFP_m-GD_m].
\end{aligned}
$$

Horizontal divergence $H$, vertical curl $\Omega_z$ and radial slope $g_r$ follow from the harmonic identities,

$$
\begin{aligned}
H&=\varepsilon_{rr}+\varepsilon_{\theta\theta}
   =-\mathcal I[kVJ],\\
\Omega_z&=\mathcal I[kWJ],\\
g_r&=\partial_r u_z=\mathcal I[kUD_m].
\end{aligned}
$$

To recover shear strain, subtract the antisymmetric part of the displacement gradient. In cylindrical coordinates the curl coefficient is $\partial_r u_\theta+(u_\theta+cmu_r)/r$. The sum of the corresponding off-diagonal derivatives is $2\varepsilon_{r\theta}=\partial_r u_\theta-(u_\theta+cmu_r)/r$. Hence for $r>0$,

$$
\begin{aligned}
\varepsilon_{\theta\theta}&=(u_r+cmu_\theta)/r,\\
\varepsilon_{rr}&=H-\varepsilon_{\theta\theta},\\
\varepsilon_{r\theta}&=\tfrac12\Omega_z-(cmu_r+u_\theta)/r .
\end{aligned}
$$

Invert the traction relations with the **receiver** moduli,

$$
\begin{aligned}
\varepsilon_{zz}&=(\sigma_{zz}-\lambda_r H)/L_r,\\
\varepsilon_{zr}&=\sigma_{zr}/(2\mu_r),\\
\varepsilon_{\theta z}&=\sigma_{z\theta}/(2\mu_r).
\end{aligned}
$$

At a free surface away from a source, these equations provide checks. Both vertical shear strains vanish and $L_r\varepsilon_{zz}+\lambda_r H=0$.

(edstat-smoothing)=

### 8. Numerical integration and the same-depth limit

#### Wavenumber sampling and far-field stress

Let $d=|z_s-z_r|$, let $r_1,r_2$ bound the radial grid and write $g$ for one Hankel kernel including its Bessel factors. The numerical part of the integral uses

$$
\begin{aligned}
 a_0&=\tfrac12\max(\Delta z_s,\Delta r),\\
 a_{\rm FULL}(r)&=\max(a_0,0.001r),\\
 a_{\rm SHEAR}(r)&=\max(a_0,0.01d,0.01r),\\
 F(k)&=k\,e^{-[ka(r)]^2}g(k).
\end{aligned}
$$

At fixed $a$ the Gaussian corresponds to a horizontal convolution with $\exp[-|\mathbf x|^2/(4a^2)]/(4\pi a^2)$. The solver applies it to each derivative kernel without differentiating $a(r)$. Changing a table spacing can therefore change the near-source response. To isolate quadrature error, vary the sampling factor $s$ with both grids fixed.

**Why the far field is sensitive.** In a uniform half-space the leading stress scales as $r^{-3}$ for a moment and $r^{-2}$ for a force. The oscillating terms of the integral are much larger than their sum. For $q=kr$, linear interpolation of $f(q)=\sqrt q\,J_m(q)$ on a grid of spacing $b$ introduces the leading error

$$
 I_b f-f=\tfrac12 b^2 f''(q)\,\theta(1-\theta)+O(b^3),
 \qquad \theta=q/b-\lfloor q/b\rfloor .
$$

The periodic factor mixes the Bessel oscillation with harmonics of $2\pi/b$. At the former spacing $b=2\pi/128$, errors add coherently when $(128p\pm1)r\,\Delta k\approx2\pi l$ for integers $p,l$. Changing the sampling factor moves the peaks. For example, $\Delta k=5.0599158\times10^{-7}$ m$^{-1}$ and $(128p-1,l)=(127,9)$ predict a peak at 879.985 km.

**Bessel evaluation.** Below $q=2$ the solver uses intrinsic Bessel functions, with separate limits on the axis. Otherwise `edgbstab.f` expands $J_m(q)=\sum_j c_j(q-t)^j$ about $t=\operatorname{nint}(4q)/4$. Substituting into $q^2J_m''+qJ_m'+(q^2-m^2)J_m=0$ gives

$$
\begin{aligned}
 c_{-2}&=c_{-1}=0,\quad c_0=J_m(t),\quad c_1=mc_0/t-J_{m+1}(t),\\
 t^2(j+1)(j+2)c_{j+2}
 & =-(j+1)(2j+1)t\,c_{j+1}\\
 &\quad -(t^2+j^2-m^2)c_j-2tc_{j-1}-c_{j-2}.
\end{aligned}
$$

For $j=0,\ldots,8$ this gives a degree-ten polynomial on $|q-t|\le1/8$. `edgwvint.f` evaluates $J_m$, its derivative and $mJ_m/q$ consistently. Terms with $ka>7$ have a Gaussian factor below $e^{-49}$. The retained range has $q\le7000$ because $a\ge0.001r$.

**Upper limit and step.** With $\mathbf v=(U,V,W)$ and the same-depth moment limit $\mathbf v_\infty$ (zero if no subtraction is used), monitor

$$
 D(k)=k^{3/2}\|\mathbf v-\mathbf v_\infty\|_2 e^{-[ka(r_1)]^2}.
$$

Start at $10^{-8}2\pi/(a_0+d+r_2)$, multiply $k$ by 1.2 and stop at $k_{\max}$ when $D$ falls to $10^{-13}$ of its running maximum. The layer propagation threshold is $10^{-15}$. Neither threshold bounds the final relative error. Adjacent radii share a grid in blocks of $\max(128\min(n_0,8),\lceil n_r/8\rceil)$ nodes, with $n_0$ material layers after subdivision and $n_r$ radii. For the last radius $R$ of each block,

$$
 h_*=\frac{2\pi}{s[a(r_1)+R]+d},\qquad
 N=\max(500,\lceil k_{\max}/h_*\rceil),\qquad h=k_{\max}/N .
$$

**Low-wavenumber endpoint.** A force spectrum can scale as $1/k$, so $F(0)$ need not vanish. The shifted Euler–Maclaurin expansion for the midpoint tail, with $\alpha=13/2$ and Bernoulli polynomials $B_j$, is

$$
 h\sum_{j=0}^{\infty} F((j+\alpha)h)
 \sim \int_0^\infty F(k)\,dk -
 \sum_{p=0}^{\infty}\frac{B_{p+1}(\alpha)}{(p+1)!}
 h^{p+1}F^{(p)}(0).
$$

Expanding $F(t_i h)$ about zero shows how to cancel the first 16 endpoint terms for smooth kernels. Replace the first six midpoints with eight nodes and weights satisfying

$$
 \sum_{i=1}^8 w_i t_i^p=\frac{B_{p+1}(13/2)}{p+1},
 \qquad 0\le p\le15 .
$$

The weights sum to six. With the upper tail truncated, the implemented sum is

$$
 h\left[\sum_{i=1}^8 w_i F(t_i h)+
 \sum_{j=6}^{N-1} F((j+1/2)h)\right].
$$

**Check the sign as well as the amplitude.** Set $\lambda=25.21168$ GPa, $\mu=31.12616$ GPa, $\rho=2700$ kg/m³, $z_r=15$ km, $z_s=14.5,15.5$ km and $r=0,1,\ldots,1000$ km due north. At 880 km for the deeper source, $r^3\sigma_{NE}/M_{NE}$ is about $+0.159182$ for a pure NE moment. Compare against the Okada point solution averaged with the same horizontal Gaussian. With $s=12$, the relative $L_2$ error of $r^3\sigma$ across 10–1000 km, both depths, six unit moments and six stress components is about $1.0\times10^{-7}$ on this grid. Check force convergence separately using $r^2\sigma$.

For forces, keep the same material properties and radial grid, use source depths of 0.5 and 1.5 km and place receivers on the free surface. Apply the same horizontal Gaussian to the reciprocal surface-load solution below. With $s=12$, the relative $L_2$ error of $r^2\sigma$ over 10–1000 km, all three unit forces and six stress components is about $4.0\times10^{-8}$. Both tests divide the norm of the residual by the norm of the reference across all samples. These values do not bound the relative error of an individual near-zero component.

#### Analytical high-wavenumber contribution

Only SHEAR snaps $z_r$ to a source depth node within $0.01\Delta z_s$. FULL keeps the specified depth. At $d=0$ displacement spectra can approach constants and tractions can grow as $k$. Test the scaled vector

$$
\mathbf b_k=\left(U,\frac{E}{k\mu_r},V,\frac{F}{k\mu_r},
                    W,\frac{G}{k\mu_r}\right)^{\mathsf T}.
$$

The preliminary scan starts at $10^{-3}2\pi/(a_0+r_2)$ with ratio 1.25. The envelope computed with $a_0$ and the full displacement spectrum sets the limit $k_0$ when it falls to $10^{-3}$ of its running maximum. If consecutive samples satisfy $\|\mathbf b_k-\mathbf b_{\rm prev}\|^2\le10^{-8}\|\mathbf b_k\|^2$, the sample gives $\mathbf v_\infty$ and the traction slopes $(E,F,G)/k$. SHEAR can accept an earlier plateau. FULL tests at $k_0$ to avoid accepting a low-wavenumber plateau. If the test fails, the solver integrates the full smoothed spectrum.

When the estimate is accepted, subtract the constant displacement and linear traction terms before numerical integration. Add their **unsmoothed** inverse transforms analytically for $r>0$. To derive the weights, use the Abel limit of the Laplace transform

$$
\mathcal L_m(t)=\int_0^\infty e^{-tq}J_m(q)\,dq
=\frac{(\sqrt{1+t^2}+t)^{-m}}{\sqrt{1+t^2}},
\quad t>0 .
$$

For $p=0,1,2$, $(-\partial_t)^p\mathcal L_m(0^+)$ equals $1,m,m^2-1$, respectively. Integration by parts for $J'_m$ and substitution of $P_m=mJ_m/q$ now give the following rows, each interpreted with the same Abel limit,

$$
\begin{aligned}
\int_0^\infty k(J,D_m,P_m)\,dk
 &=\frac{(m,-1,m)}{r^2},\\
\int_0^\infty k^2(J,D_m,P_m)\,dk
 &=\frac{(m^2-1,-2m,m^2)}{r^3}.
\end{aligned}
$$

For example, the constant part of $U$ contributes $mU_\infty/r^2$ to $u_z$ and $-2mU_\infty/r^3$ to $g_r$. The two rows are `bs` and `bs1` in the analytical branch of `edgwvint.f`.

### 9. Zero horizontal distance and the point singularity

At $r=0$ with $z_s\ne z_r$ the physical field is regular. Insert the small-$q$ series of Section 4 into Section 7 **before** dividing by $r$. Define $I[X]=\mathcal I_{a(0)}[X]$ and $K[X]=I[kX]$. The nonzero candidates are as follows.

**Order zero.** $D_0\simeq-q/2$ gives equal horizontal normal strains,

$$
\begin{aligned}
u_z&=I[U],\qquad \sigma_{zz}=I[E],\\
\varepsilon_{rr}&=\varepsilon_{\theta\theta}=-K[V]/2 .
\end{aligned}
$$

**Order one.** $D_1,P_1\to 1/2$. Use either $(a_r,a_\theta;X,Y)=(u_r,u_\theta;V,W)$ or $(\sigma_{zr},\sigma_{z\theta};F,G)$. Then

$$
\begin{aligned}
a_r&=I[X+cY]/2,\qquad a_\theta=-c a_r,\\
g_r&=K[U]/2 .
\end{aligned}
$$

**Order two.** $D_2,P_2\simeq q/4$, so the displacements vanish on the axis but the in-plane strain can remain finite,

$$
\begin{aligned}
\varepsilon_{rr}&=K[V+cW]/4,\\
\varepsilon_{\theta\theta}&=-\varepsilon_{rr},\qquad
\varepsilon_{r\theta}=-c\varepsilon_{rr}.
\end{aligned}
$$

Convert the vertical tractions to strains as in Section 7. The azimuth at the axis is arbitrary. Restore the angular factors and rotate to a fixed Cartesian frame before comparing limits.

When **both** $r=0$ and $z_s=z_r$, the ideal point source is singular. The analytic branch skips this entry, leaving zeros. The direct branch can return a smoothed value. When the first distance is zero and the receiver lies on a source depth node within the stated tolerance, `edcgrn.f` substitutes the second radial entry for the first at that depth. The replacement depends on grid spacing. Avoid interpreting a coincident sample as a physical self-stress.

### 10. How to read the tables

Each receiver depth has three text files `edgrn.ss`, `edgrn.ds` and `edgrn.cl`. After the comment lines, all three start with the same nine values,

$$
n_r,\ r_1,\ r_2,\ n_z,\ z_{s1},\ z_{s2},\ z_r,\ \lambda_r,\ \mu_r .
$$

Lengths are in metres and moduli in pascals. Source depth is the outer loop and distance the inner loop. With indices starting at one, data record $(i_z-1)n_r+i_r$ contains the coefficients for the selected pair. The order for `.ss` and `.ds` is

$$
\begin{aligned}
1\text{–}5 &:~ u_z,\ u_r,\ u_\theta,\ \varepsilon_{zz},\ \varepsilon_{rr},\\
6\text{–}10 &:~\varepsilon_{\theta\theta},\ \varepsilon_{zr},\
\varepsilon_{r\theta},\ \varepsilon_{\theta z},\ g_r .
\end{aligned}
$$

`.cl` omits columns 3, 8 and 9 by axial symmetry. All three tables use metres for displacement. Strain and slope are dimensionless. The solver computes the kernels in double precision and writes SHEAR data rows in `E14.6` format.

(edstat-full)=
## FULL · Moment tensors and point forces

### Source-plane jumps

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

### Projection onto the six source bases

The [P–SV and SH systems](#edstat-systems) and [matching conditions](#edstat-matching) also apply to FULL. For each order use the same displacement coefficients $U,V,W$ and tractions $E,F,G$. Here $\chi$ denotes the sign called $c$ in the SHEAR tables. We reserve $c$ for the cosine of azimuth below.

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

FULL applies the low-wavenumber endpoint correction to both forces and moments. At equal depths a moment may have a constant high-wavenumber displacement limit. After a plateau check the solver subtracts that limit, integrates the residual and restores the analytic inverse. This subtraction does not apply to the force spectrum. Refine both grids and vary the sampling parameter, particularly when the distance is only a few cells. Coincidence is singular. FULL rejects requests whose interpolation needs that node, including requests inside its cell.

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

The numerical check evaluates source derivatives by complex steps and receiver derivatives by centered fourth-order differences. At the surface $\varepsilon_{az}=0$ and $\varepsilon_{zz}=-\lambda(\varepsilon_{NN}+\varepsilon_{EE})/L$. With a source at 6 km, eight receivers at ranges up to 10 km and 50 m spacing in both table axes, the largest relative $L_2$ errors over the nine unit sources were 0.025% for displacement, 0.046% for strain, 0.047% for stress and 0.050% for tilt. These values characterize that grid and model.

(edstat-shear)=
## SHEAR · From fault slip to deformation

In the fault geometry below, $L$ denotes length and $P$ denotes potency (slip times area). These symbols previously denoted a modulus and the applied force. Equation numbers (1)–(36) refer to the dislocation and half-space solutions.

### Geometry and slip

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

### Static equilibrium and equivalent moments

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

### Midpoint quadrature on the fault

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

### Three tables for five independent source components

In `edcgrn.f` the files `edgrn.ss`, `edgrn.ds` and `edgrn.cl` share a header

$$
(n_r,r_1,r_2,n_z,z_1,z_2,z_r,\lambda_r,\mu_r).
\tag{9}
$$

Here 1 and 2 denote the lower and upper endpoints of each grid. Each file contains all radii at one source depth before the next depth. EDSTAT2027 checks that the grids, observation depth $z_r$ and receiver Lamé constants agree. Use metres and pascals. For unit potency, the two shear files have ten values per node. The file order is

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

These are the five entries of `pmoment`. The SHEAR unit-potency calculation already includes the source rigidity. Multiplying (11) by $\mu_s$ again during table summation would count it twice.

### Interpolation and azimuthal dependence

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

For $r>r_2$ or $z_s'\notin[z_1,z_2]$, EDSTAT2027 warns and skips that contribution. For $r\le r_1$ it uses the first radial node. Write $i=1+\lfloor u\rfloor$, $j=1+\lfloor v\rfloor$, $a=u-i+1$, $b=v-j+1$. Linear interpolation in radius followed by linear interpolation in depth gives, for each stored quantity $F$,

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

#### Tilt on the axis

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

**Limits of the table.** For $r_1>0$ the first sample is off the axis. For $r_1=0$, if $z_r$ is inside the depth grid and within $0.01\Delta z$ of a source node, EDSTAT2027 replaces that node's first radial sample with its second. An axial estimate is approximate if the table starts at positive radius or if the replaced node contributes to the interpolation. A point source at the receiver itself is singular, even if the program returns finite values. Each call to `edcgrn` issues one warning on encountering the first such axial pair.

### Cartesian strain, tilt and stress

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

(edstat-okada)=
## OKADA · Analytical solution in a homogeneous half-space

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

For the half-space, add a field with zero body force whose surface traction cancels the traction of (23). In the horizontal Fourier domain a decaying shear mode is proportional to $e^{k_h Z}$ for upward coordinate $Z\le0$. Coupling horizontal and vertical displacement gives a double root $k_h$ of the static characteristic equation and adds $Z e^{k_h Z}$. This explains why the image contribution contains a term linear in the observation height as well as an ordinary reflected term. [Okada (1992), equations 1–3 and tables 2–9](https://www.bosai.go.jp/e/pdf/Okada_1992_BSSA.pdf) evaluates these terms analytically. The following formulas specialize the solution to the two shear components used by EDSTAT2027.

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

A receiver at a point source or on a fault edge can give `IRET=1` and zero components. The wrapper continues summation. Such zeros cannot establish a physical null. The Okada interface uses single-precision arguments and return values, with double-precision internal expressions and accumulation in EDSTAT2027.

(edstat-code)=
## Equations, routines and checks

### Layered propagation and SHEAR tables

| Stage | Fortran routines | Result |
| --- | --- | --- |
| Model and geometry (Section 1) | `edbuild`, `edgsublay`, `edglayer` | Homogeneous layers and depth indices |
| Spectral source (Sections 2–4) | `edgmoment`, `edgkern` | Order, parity and source jumps |
| Propagation (Section 5) | `edgmatrix`, `edgmatinv`, `edghask` | Modal bases and layer propagators |
| Source matching (Section 6) | `edgpsv`, `edgsh`, `gemp` | Receiver displacement and traction spectra |
| Inversion (Sections 7–9) | `edgbstab`, `edgwvint` | Radial functions including the axis limits |
| Table transfer (Section 10) | `edbuild`, `edcgrn` | Shared grid, receiver moduli and data rows |

### FULL and shared routines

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

### Dislocation synthesis and consistency checks

| File or routine | Role | Equations |
| --- | --- | --- |
| `edsynth.f` | Read stations, profiles or grids and select the medium | (1)–(2), (9), (24) |
| `edcdisc.f` | Place cell centres and compute five source weights | (1)–(2), (6)–(8), (11) |
| `edcgrn.f` | Read tables, interpolate, sum, rotate and form tilt | (9)–(19) |
| `okada.f`, `dc3d.f`, `dc3d0.f` | Rotate to fault coordinates, calculate analytical fields and derivatives, rotate back | (21)–(36) |
| `edcoutput.f` | Convert strain to stress and write selected columns | (19)–(20) |

A useful check is a vertical strike-slip fault with $\phi=\gamma=0$, $\delta=90^\circ$. Equation (11) leaves just $p_1=P$. Due north of a cell, (14) gives $A_s=0$ and $B_s=P$. Only the transverse group in (15) survives. Reversing slip must reverse every output.

For a homogeneous test, use the same finite rectangle or the same point potency in both Fortran branches. Avoid fault edges, inspect the warnings and vary the table spacing and fault subdivision separately.

(edstat-axis)=
### Independent check of tilt on the axis

Place a point source at depth $h>0$ directly below a free surface receiver in a homogeneous half-space. Choose $h$ at a source depth node. The unit-potency $xz$ component of `DC3D0` gives the unsmoothed radial amplitude

$$
u_{z,\rm ds}(r)=\frac{3h^2r}{2\pi(r^2+h^2)^{5/2}}.
$$

The surface shear traction vanishes, so $E_0=0$. Differentiating at $r=0$ gives $D_0=3/(2\pi h^3)$. Thus the two tilt components are $-3(p_2,p_5)/(2\pi h^3)$ before smoothing.

For a direct comparison with SHEAR, include its Gaussian smoothing radius $a_*=\max(\Delta r/2,\Delta z/2,0.01h)$ on the axis. The radial amplitude above is $-h\,\partial_r$ applied to $h/[2\pi(r^2+h^2)^{3/2}]$, whose horizontal Fourier transform is $e^{-kh}$. Multiplying the spectrum by $e^{-(ka_*)^2}$ and using $J_1'(0)=1/2$ gives the reference derivative with $t=kh$,

$$
D_{\rm smooth}=\frac{1}{4\pi h^3}
\int_0^\infty t^3 e^{-t-(a_* t/h)^2}\,dt .
$$

Use this value in place of $D_0$ to check the smoothed table. Even as both grid spacings decrease, the radius remains at least $0.01h$. See [smoothing and integration](#edstat-smoothing).

The layered formulation follows [Wang, Lorenzo-Martín and Roth (2003)](https://doi.org/10.1016/S0098-3004%2802%2900111-5). The [NIED DC3D and DC3D0 documentation](https://www.bosai.go.jp/information/dc3d_e.html) gives the general analytical source conventions and complementary derivations.
