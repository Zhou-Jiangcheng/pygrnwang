# EDGRN mathematical derivation

EDGRN tabulates the static deformation caused by a point dislocation. Fix the receiver depth $z_r$. For each source depth $z_s$ and horizontal distance $r$, three tables store the radial functions needed for any shear dislocation. [EDCMP](edcmp-derivation.md) supplies the azimuthal factors, interpolates in $(r,z_s)$ and sums the contributions of fault elements.

This chapter describes the three dislocation tables. [EDSTAT2027 FULL](edstat2027.md) uses six tables with different physical units and a separate spectral taper.

The derivation follows [Wang, Lorenzo-Martín & Roth (2003)](https://doi.org/10.1016/S0098-3004%2802%2900111-5), Sections 2–3 and Appendices A–B. The signs, integration weights and file layout below refer to the [EDGRN source distributed with pygrnwang](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/main/fortran_src_codes/edgrn2.0_src).

## 1. Static equilibrium in a layered half-space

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

### From the model to homogeneous layers

Use SI units in EDGRN. Two model rows at the same depth specify an interface. Across a finite interval each $p\in\{\rho,v_p,v_s\}$ varies linearly between its endpoint values. `edgsublay.f` samples the midpoint of each of $N$ equal sublayers, with

$$
N=\max\left(1,\operatorname{nint}\left[
 \max_p\frac{2|p_2-p_1|}{0.05(p_2+p_1)}
\right]\right).
$$

Here $\operatorname{nint}$ rounds to the nearest integer. The final layer extends to infinity. `edglayer.f` inserts $z_s$ and $z_r$ into the sorted interface depths and removes duplicates. At an exact interface the material index `nno` selects the layer below. `edgmain.f` replaces nonpositive $v_s$ by $0.01v_p$, so such an input represents a weak elastic solid.

## 2. Horizontal transform and azimuthal order

Let $k>0$ be the horizontal wavenumber, $q=kr$ and $\nabla_h=(\partial_x,\partial_y,0)$. EDGRN uses two real azimuthal factors $A$ and $B$. Write $c$ for `ics` and $m$ for `ms`.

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

## 3. From equilibrium to the two first-order systems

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

EDGRN retains the seismic names P–SV and SH for these static systems. `edgkern.f` returns `y(1:6)` in the order $(U,E,V,F,W,G)$.

## 4. Point moment and source-plane jumps

A shear dislocation with slip $D$, area $\Delta A$, unit slip direction $\mathbf s$ and unit normal $\mathbf n$ has $\mathbf s\cdot\mathbf n=0$. Its symmetric imposed strain integrated over the source volume is $D\Delta A(s_i n_j+n_i s_j)/2$. Contracting with the source elasticity tensor gives

$$
M_{ij}=M(s_i n_j+n_i s_j),\qquad M=\mu_s D\Delta A .
$$

The subscript $s$ denotes the source layer. Write $\delta_h=\delta(x)\delta(y)$ and $\delta_s=\delta(z-z_s)$. A concentrated stress release $M_{ij}\delta_h\delta_s$ is equivalent to the body force $f_i=-M_{ij}\partial_j(\delta_h\delta_s)$. This fixes the sign in equilibrium.

### Jump in physical space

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

### Projection onto the three harmonics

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

Every unlisted jump is zero. These six entries are `sfct(i)` multiplied by $k$ raised to the integer power `kpower(i)` in `edgmoment.f`. `edgmain.f` sets the numerical amplitude to $\mu_s$ for all three tables, corresponding to $D\Delta A=1\,\mathrm{m^3}$ for shear slip. For `.cl` the amplitude specifies $M_{zz}$ directly.

## 5. Layer matrices and stable propagation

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

### Small wavenumber times thickness

For $|x_h|\le10^{-3}$, `edgpsv.f` calls [`edghask.f`](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/fortran_src_codes/edgrn2.0_src/edghask.f) with signed thickness $h$. It evaluates $s_h$ as $1+x_h^2/6+x_h^4/120$, with $s_h=1$ at $x_h=0$.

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

### Keeping the two P–SV solutions independent

If both columns of a propagated basis accumulate the same dominant growing mode, the source match becomes ill-conditioned. For $|kh|>10^{-3}$, `edgpsv.f` first expresses the two incoming solution columns $Y$ in modal coordinates $C_0=\mathsf L(0)^{-1}Y$. Let $P_g$ select the growing rows, $(1,3)$ downwards and $(2,4)$ upwards. Form

$$
\begin{aligned}
Q&=\frac{\operatorname{adj}(P_g C_0)}
 {\|C_0^{(1)}\|_2\|C_0^{(2)}\|_2},\qquad w=e^{-|kh|},\\
Y_{\rm out}&=\mathsf L(h)\,[w\mathsf D(h)]\,C_0 Q .
\end{aligned}
$$

Here $C_0^{(j)}$ is column $j$ of $C_0$. The adjugate identity makes $P_g C_0 Q$ proportional to the identity. Each new column carries only one growing mode, and $w\mathsf D$ contains only $1$ and $w^2$. A previously saved receiver basis on this branch must also be multiplied on the right by $wQ$ so that it uses the same coefficients as the source basis. For SH the corresponding factor is the scalar $w$.

## 6. Boundary conditions and source matching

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

For efficiency, the code accumulates $k|h|$ outwards from the source. Where $\exp(-\sum k|h|)\le10^{-8}$, the remote stack can be replaced by locally decaying solutions. A receiver outside the retained interval contributes zero at this $k$. This attenuation criterion gives no relative error bound for the final integral.

## 7. Recovering the ten radial functions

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

## 8. Numerical integration and the same-depth limit

### Smoothing and sampling

A nonzero vertical separation $d=|z_s-z_r|$ damps high wavenumbers through $e^{-kd}$. EDGRN additionally smooths the numerically integrated spectrum. With table spacings $\Delta r$ and $\Delta z_s$ it uses

$$
\begin{aligned}
a_0&=\tfrac12\max(\Delta z_s,\Delta r),\\
a(r)&=\max(a_0,0.01d,0.01r),\\
\mathcal I_a[g]&\simeq
 \Delta k\sum_{j=1}^{N_k} k_j e^{-[k_j a(r)]^2}g(k_j),\\
k_j&=j\Delta k .
\end{aligned}
$$

At fixed $a$ this multiplier is the horizontal Fourier transform of $e^{-r^2/(4a^2)}/(4\pi a^2)$. Thus decreasing the table spacing can change the near-source kernel itself. At each distance the same weight is applied to each derivative kernel, without differentiating $a(r)$.

Write $\mathbf v=(U,V,W)$ and $\mathbf v_\infty$ for the subtracted constant described below, zero when no subtraction is used. With $r_1,r_2$ the minimum and maximum distances, `edgwvint.f` monitors

$$
D(k)=k^{3/2}\|\mathbf v-\mathbf v_\infty\|_2
             e^{-[ka(r_1)]^2}.
$$

It starts at $10^{-8}2\pi/(a_0+d+r_2)$, increases $k$ by a factor of 1.2 and stops at $k_{\max}$ when $D$ is at most $10^{-3}$ of its running maximum. For the input sampling factor $s$ (`wavenumber_sampling_rate`),

$$
\begin{aligned}
\Delta k_*&=\frac{2\pi}{s[a(r_1)+r_2]+d},\\
N_k&=500+\operatorname{nint}(k_{\max}/\Delta k_*),\\
\Delta k&=k_{\max}/N_k .
\end{aligned}
$$

`edgbstab.f` tabulates $\sqrt q(J,D_m,P_m)$ using $2D_m=J_{m-1}-J_{m+1}$ and $2P_m=J_{m-1}+J_{m+1}$. Linear interpolation at spacing $2\pi/128$ and multiplication by $\sqrt{k/r}$ restore the factor $k$. Beyond 2048 periods the code reuses a final period and corrects the extra $1/q$ in $P_m$. To test convergence, vary $s$ at fixed grids and then refine the grids separately.

### Analytical high-wavenumber contribution

`edgmain.f` snaps $z_r$ to a source depth node when the separation is at most $0.01\Delta z_s$. At $d=0$ displacement spectra can approach constants and tractions can grow as $k$. Test the scaled vector

$$
\mathbf b_k=\left(U,\frac{E}{k\mu_r},V,\frac{F}{k\mu_r},
                    W,\frac{G}{k\mu_r}\right)^{\mathsf T}.
$$

The preliminary scan starts at $10^{-3}2\pi/(a_0+r_2)$ with ratio 1.25. Its limit comes from the same envelope test using $a_0$ and the full displacement spectrum. If consecutive samples satisfy $\|\mathbf b_k-\mathbf b_{\rm prev}\|^2\le10^{-8}\|\mathbf b_k\|^2$ by the end of the scan, the code estimates $\mathbf v_\infty$ and the traction slopes $(E,F,G)/k$ from that sample. Otherwise it integrates the full smoothed kernel.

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

## 9. Zero horizontal distance and the point singularity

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

## 10. How to read the tables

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

`.cl` omits columns 3, 8 and 9 by axial symmetry. Its header labels displacements `cm`, but `edgmain.f` writes the same unscaled displacement array and `edcgrn.f` reads it directly in metres. Strains and the slope are dimensionless. EDGRN evaluates the kernels in double precision and writes data rows with `E14.6` formatting.

### Equations and routines

| Stage | Fortran routines | Result |
| --- | --- | --- |
| Model and geometry (Section 1) | `edgmain`, `edgsublay`, `edglayer` | Homogeneous layers and depth indices |
| Spectral source (Sections 2–4) | `edgmoment`, `edgkern` | Order, parity and source jumps |
| Propagation (Section 5) | `edgmatrix`, `edgmatinv`, `edghask` | Modal bases and layer propagators |
| Source matching (Section 6) | `edgpsv`, `edgsh`, `gemp` | Receiver displacement and traction spectra |
| Inversion (Sections 7–9) | `edgbstab`, `edgwvint` | Radial functions including the axis limits |
| Table transfer (Section 10) | `edgmain`, `edcgrn` | Shared grid, receiver moduli and data rows |

Continue to [EDCMP source synthesis](edcmp-derivation.md) or the [worked static example](edgrn_edcmp.md).
