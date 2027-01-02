# Static and dynamic finite faults

`synthesize_finite_fault` accepts one source dictionary or a list of segments. Use the same fault geometry, final slip and focal mechanisms for all three solvers. The library directory selects the backend.

| Library | Receiver | Return value |
| --- | --- | --- |
| [EDSTAT2027 FULL](edstat2027.md), `edstat2027.json` | One triple or an array of triples at the table depth | `(None, data)` with shape `(C,)` or `(N, C)` |
| [QSEIS2027](qseis2027.md) or [QSSP2027](qssp2027.md), `green_lib_info.json` | One triple | `(time_s, data)` with shape `(C, samples)` |

## Static stress on a dipping fault

Use the FULL library from the {ref}`quickstart <quick-edstat>` or run `python examples/edstat2027.py` from the repository root. The example uses two receivers, three active cells and a zero-slip cell. The unified interface takes positions in **km** and returns float32 stress in Pa, in **EE, EN, EU, NN, NU, UU** order. The native `seek_edstat2027` interface takes metres and returns NED components.

```python
from pygrnwz.finite_fault import synthesize_finite_fault

fault = dict(
    shape="rectangle", center=(0., 0., 6.1), length_km=2., width_km=0.4,
    n_strike=2, n_dip=2, strike_deg=15., dip_deg=30., rake_deg=90.,
    slip_m=[[0.1, 0.2], [0., 0.15]], shear_modulus_pa=30e9,
)
time_s, stress = synthesize_finite_fault(
    "edstat-example", fault, [[3., 4., 0.], [-2., 1., 0.]], output_type="stress",
)
assert time_s is None and stress.shape == (2, 6)
```

Static outputs are `disp` (E, N, U in m), `strain` (tensor shear), `stress` and `tilt` (E, N in radians relative to the downward vertical). For a static point you can add `force_n=(FN, FE, FD)` in newtons, alone or with `tensor_nm`. Time histories, rupture delays and rise times do not affect the static field. Omit `sampling_num` and `start_time_s`. Keep the two manifest types in separate directories.

## Run a two-cell rupture

Run the {ref}`regional examples <quick-regional>` from the repository root, then reuse either library.

```console
python examples/qseis2027.py
python examples/qssp2027.py
python examples/finite_fault.py examples/output/qseis2027/library --output-type stress
python examples/finite_fault.py examples/output/qssp2027/library --output-type stress
```

```python
from pygrnwz.finite_fault import synthesize_finite_fault

library = "examples/output/qseis2027/library"
fault = dict(
    shape="rectangle", top=(-2., -1., 10.), length_km=4., width_km=2.,
    strike_deg=0., dip_deg=0., n_strike=2, n_dip=1,
    shear_modulus_pa=30e9, slip_m=[[0.10, 0.25]], rake_deg=[[20., 45.]],
    hypocenter_km=(1., 1.), rupture_velocity_km_s=2., rise_time_s=4.,
)
time_s, stress_pa = synthesize_finite_fault(
    library, fault, receiver=(600., 0., 3.), output_type="stress",
)
```

The cells have area 4 km² each, moments $1.2\times10^{16}$ and $3.0\times10^{16}$ N m, and rupture times 0 and 1 s. Their centers are at north offsets −1 and +1 km. The tutorial has one source depth, so the plane is horizontal. Its 300 km distance spacing demonstrates the interface. Refine the grid for quantitative near-source waveforms. The two libraries contain different native pulses. Match their time histories before comparing amplitudes across solvers.

## Specify the source

Use `coordinates="local"` for (north, east, depth) in km or `coordinates="geographic"` for (latitude, longitude, depth) in degrees, degrees and km. Depth increases downward. Use the same coordinates for `receiver`.

| `shape` | Position | Extent and quadrature |
| --- | --- | --- |
| `"point"` (default) | `center` | One source |
| `"rectangle"` | `top`, the starting end of the upper edge, or `center`, the centroid | `length_km`, `width_km`, `n_strike` and `n_dip` (one each by default) |
| `"disk"` | `center` | `radius_km`, `n_radius` and `n_azimuth` (defaults 4 and 12) |
| `"gaussian"` | `center` | `sigma_km` with the same radial and angular counts, cut at four standard deviations |

```python
source = dict(center=(0., 0., 10.), moment_nm=4.2e16,
              strike_deg=0., dip_deg=0., rake_deg=45.)
disk = dict(source, shape="disk", radius_km=2., n_radius=8, n_azimuth=16)
gaussian = dict(source, shape="gaussian", sigma_km=0.5)
time_s, motion_m = synthesize_finite_fault(library, disk, (600., 0., 3.))
```

- Set `strike_deg`, `dip_deg`, `rake_deg` and total `moment_nm`. The optional `weights` distribute this moment among the cells. Alternatively, use `shear_modulus_pa` and `slip_m` for a distributed source. A point can instead supply `tensor_nm` in north, east, down (NED) order NN, NE, ND, EE, ED, DD, in N m.
- `rake_deg`, `weights`, `slip_m`, `shear_modulus_pa`, `onset_s` and `rise_time_s` accept a scalar or an array broadcastable to `(n_dip, n_strike)` or `(n_radius, n_azimuth)`. Zero weight or slip removes a cell. To vary the sampled `moment_rate` by cell, supply separate records.
- For dynamic area quadrature, build with `source_shape="point"` and zero radius. Spatial smoothing recorded in the metadata prevents a second area integration. For older QSEIS libraries, check that `source_radius_ratio` was zero. A point record can read an existing spatially filtered library directly. Solver windows act during construction. The quadrature here evaluates a distribution on the chosen fault plane.
- The dynamic result is `(time_s, data)` at the library sampling interval. `data` has shape `(components, samples)` and dtype `float32`. Vectors are east, north, up (ENU). Symmetric tensors are EE, EN, EU, NN, NU, UU, with tensorial shear strain. Scalar data keep one row.

Both dynamic readers support `disp` (m), `velo` (m/s), `acce` (m/s²), `strain` (dimensionless), `stress` (Pa), `rota` (rad) and `strain_rate`, `stress_rate` and `rota_rate` per second. QSEIS2027 also provides `volume` (volumetric strain). QSSP2027 also provides `gravitation` and `gravimeter` (m/s²). Build the required observables before reading.

## From the wave equation to the source integral

The {ref}`QSEIS2027 <qseis-finite>` and {ref}`QSSP2027 <qssp-finite>` derivations give the linear operators and boundary conditions of each model. Write $\mathcal L$ for the wave operator and $G_{ij}$ for the displacement due to an impulsive unit force. A dislocation on $\Sigma$ gives a distribution of force couples with moment per unit area $m_{jk}$. A star denotes time convolution.

$$
\begin{aligned}
\mathcal L_{i\ell}G_{\ell j}(\mathbf x,\boldsymbol\xi,t)
 &=\delta_{ij}\delta_3(\mathbf x-\boldsymbol\xi)\delta(t),\\
b_j(\mathbf x',t)
 &=-\partial_{x'_k}\int_\Sigma m_{jk}(\boldsymbol\xi,t)
    \delta_3(\mathbf x'-\boldsymbol\xi)\,dA,\\
u_i(\mathbf x,t)&=\int G_{ij}(\mathbf x,\mathbf x',\cdot)*b_j(\mathbf x',\cdot)\,d^3x'\\
 &=\int_\Sigma \partial_{\xi_k}G_{ij}(\mathbf x,\boldsymbol\xi,\cdot)
   *m_{jk}(\boldsymbol\xi,\cdot)\,dA .
\end{aligned}
$$

Integration by parts moves the spatial derivative to the source argument of $G$ and cancels the minus sign. Any linear receiver measurement can be applied under this integral. The readers perform the point-source contraction and the conversion to the requested quantity, including the stored pulse.

Let strike $\phi$ increase clockwise from north, dip $\delta$ toward the right of strike and rake $\lambda$ toward updip. In NED, $\mathbf a$ points along strike, $\mathbf b$ down dip, $\mathbf n$ toward the upper side and $\mathbf d$ along slip. Contract the isotropic stiffness tensor with the slip discontinuity $D\mathbf d$ across a cell of area $A$. The bulk term vanishes because $\mathbf d\cdot\mathbf n=0$.

$$
\begin{aligned}
\mathbf a&=(\cos\phi,\sin\phi,0),\\
\mathbf b&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf b\times\mathbf a,\qquad
\mathbf d=\cos\lambda\,\mathbf a-\sin\lambda\,\mathbf b,\\
M_{jk}&=A C_{jk\ell m}D d_\ell n_m
      =\mu A D(d_j n_k+n_j d_k),\\
M_0&=\sqrt{M_{jk}M_{jk}/2}=\mu A D .
\end{aligned}
$$

The last equality follows from the unit lengths and orthogonality. For $N$ equal-area or equal-profile-mass cells, the reader uses one of two moment assignments.

$$
M_{0i} =
\begin{cases}
M_0 w_i/\sum_j w_j, & \text{moment},\\
\mu_i D_i A_{\rm eff}/N, & \text{slip}.
\end{cases}
$$

Weights default to one. The first formula conserves total scalar moment even if rakes differ. The scalar moment of the summed tensor can be smaller because mechanisms can cancel.

## Integrate on the fault plane

For a rectangle, use zero-based indices $j,k$ along strike and down dip. Midpoint quadrature divides the area equally. The factor $10^6$ converts km² to m².

With `center`, subtract $(L/2,W/2)$ from $(u_i,v_i)$ before computing the spatial offset. The rupture hypocenter still uses distances from the upper corner.

$$
\begin{aligned}
\boldsymbol\xi_i&=\boldsymbol\xi_0+u_i\mathbf a+v_i\mathbf b,\\
u_i&=(j+1/2)L/N_s,\quad v_i=(k+1/2)W/N_d,\quad
A_{\rm eff}=10^6 LW.
\end{aligned}
$$

For a circular source, take the origin at its center. The polar Jacobian is $r$. Divide the cumulative mass of the radial profile $f$ into equal intervals and evaluate each interval at its midpoint in cumulative mass.

$$
\begin{aligned}
u_i&=r_i\cos\theta,\qquad v_i=r_i\sin\theta,\qquad
\theta=2\pi j/N_\theta,\qquad q=(k+1/2)/N_r,\\
q&=\frac{\int_0^{r_i}r\,f(r)\,dr}{\int_0^{r_{\max}}r\,f(r)\,dr},
\qquad A_{\rm eff}=10^6\,2\pi\int_0^{r_{\max}}r\,f(r)\,dr .
\end{aligned}
$$

For the disk $f=1$ to radius $a$. For the Gaussian, $f=\exp[-r^2/(2\sigma^2)]$ to $4\sigma$. Integrating and inverting gives

$$
\begin{aligned}
r_{\rm disk}&=a\sqrt q,\qquad &A_{\rm disk}&=10^6\pi a^2,\\
r_{\rm Gaussian}&=\sigma\sqrt{-2\ln[1-q(1-e^{-8})]},\qquad
&A_{\rm Gaussian}&=10^6\,2\pi\sigma^2(1-e^{-8}).
\end{aligned}
$$

A scalar `slip_m` is uniform on a disk and sets the peak of the Gaussian profile. Array values scale the profile within each cell.

## Static summation and reference frame

Set acceleration to zero in the equation of motion. Integration by parts transfers the derivative of a point couple onto the static force Green tensor. For slip direction $d$, normal $n$, cell area $A_i$ in m², slip $D_i$ in m and point force $P$ in N, the result is

$$
\begin{aligned}
M_{jk}^{(i)} &= \mu_i A_i D_i (d_j n_k+n_j d_k),\\
u_l^{\rm stat}(\mathbf x) &=
\sum_i\left[
  \partial_{\xi_k}G^{\rm stat}_{lj}(\mathbf x,\boldsymbol\xi_i) M_{jk}^{(i)}
  +G^{\rm stat}_{lj}(\mathbf x,\boldsymbol\xi_i)P_j^{(i)}
\right],\\
B &= \begin{pmatrix}0&1&0\\1&0&0\\0&0&-1\end{pmatrix},
\quad u_{\rm ENU}=Bu_{\rm NED},\quad
T_{\rm ENU}=BT_{\rm NED}B^{\mathsf T}.
\end{aligned}
$$

The displacement gradient gives strain by symmetrization and stress by Hooke's law. The six {ref}`EDSTAT2027 radial kernels <edstat-full>` already include these derivatives. Sum in float64 before converting basis and rounding. The static library interpolates only source depth and radius. Set `interpolate_type=0` for nearest nodes. A positive interpolation weight at a coincident point is invalid. Geographic distances and initial bearings use a 6371 km sphere. EDSTAT2027 uses these offsets in the source's tangent plane, with no additional rotation at the receiver.

## Dynamic receiver rotation

Local geometry uses the horizontal offsets $(N,E)$ of $u\mathbf a+v\mathbf b$ and depth $z_0+v\sin\delta$. In geographic mode the same horizontal offsets define a great-circle step from latitude and longitude $(p_0,l_0)$ on a sphere of radius $R=6371$ km. Angles below are radians. Strike is measured from local north at each cell.

$$
\begin{aligned}
h&=\sqrt{N^2+E^2}/R,\qquad \psi=\operatorname{atan2}(E,N),\\
p&=\arcsin(\sin p_0\cos h+\cos p_0\sin h\cos\psi),\\
l&=l_0+\operatorname{atan2}(\sin\psi\sin h\cos p_0,\cos h-\sin p_0\sin p).
\end{aligned}
$$

Let the receiver be at $(b,l+\Delta l)$. Project its unit radius onto the local north, east and radial axes of the source. The resulting $X,Y,Z$ give the arc length and forward azimuth $\alpha$. Reversing the two endpoints and reversing the ray gives the forward azimuth $\beta$ at the receiver.

$$
\begin{aligned}
X&=\cos p\sin b-\sin p\cos b\cos\Delta l,\qquad Y=\cos b\sin\Delta l,\\
Z&=\sin p\sin b+\cos p\cos b\cos\Delta l,\\
r&=R\operatorname{atan2}(\sqrt{X^2+Y^2},Z),\qquad
\alpha=\operatorname{atan2}(Y,X),\\
\beta&=\operatorname{atan2}(\cos p\sin\Delta l,
  \sin b\cos p\cos\Delta l-\cos b\sin p).
\end{aligned}
$$

The point reader uses $\alpha$ for the radiation pattern and for its ENU rotation. Correct the receiver orientation by $\gamma=\beta-\alpha$ before summing. In local coordinates $\gamma=0$. Scalars are unchanged. At the antipode the ray azimuth is ambiguous.

$$
Q=\begin{pmatrix}\cos\gamma&\sin\gamma&0\\-\sin\gamma&\cos\gamma&0\\0&0&1\end{pmatrix},
\qquad \mathbf v'=Q\mathbf v,\qquad T'=QTQ^\mathsf T .
$$

## Rupture, moment rate and absolute time

With `rupture_velocity_km_s`, the rupture front starts at `hypocenter_km=(u_h, v_h)`, defaulting to $(0,0)$ in the segment plane. Without a velocity only the prescribed onset remains.

$$
\tau_i=t_i^{\rm onset}+\frac{\sqrt{(u_i-u_h)^2+(v_i-v_h)^2}}{V_r}.
$$

By default each cell retains the library pulse. To add a causal filter $h$, supply nonnegative relative `moment_rate` samples on the native grid and normalize by their sum, or specify `rise_time_s` $T>0$. The latter uses $s(t)=[1-\cos(2\pi t/T)]/T$ on $[0,T]$. This extra convolution leaves the stored pulse in place. Omit it if the library already contains the desired source history.

For $x=t/T$ and $w=2\pi$, integrate the pulse and its first moment over each sampling interval.

$$
\begin{aligned}
F(x)&=\int_0^x(1-\cos wy)\,dy=x-\sin(wx)/w,\\
G(x)&=\int_0^x y(1-\cos wy)\,dy
=x^2/2-x\sin(wx)/w+(1-\cos(wx))/w^2,\\
x_j&=\min(j\Delta t/T,1),\\
m_j&=F(x_{j+1})-F(x_j),\\
p_j&=(T/\Delta t)[G(x_{j+1})-G(x_j)]-jm_j .
\end{aligned}
$$

Deposit $m_j-p_j$ into sample $j$ and $p_j$ into sample $j+1$. Summing gives $\sum h[k]=1$ and $\sum k\Delta t\,h[k]=T/2$, including fractional durations.

The library nodes bracket source depth, receiver depth and distance. For each coordinate use linear weights $(1-f,f)$ with $f=(x-x_0)/(x_1-x_0)$ and multiply the three weights to get $W_{ia}$ for cell $i$ and node $a$. Set `interpolate_type=0` for nearest nodes. Out-of-range coordinates and interpolation through a coincident point source and receiver raise errors.

QSSP uses `time_reduction` for the node start $t_{0a}$. QSEIS uses $r_a/V_{\rm red}$ for positive reduction velocity and zero otherwise. With Earth flattening, multiply $r_a$ by $(R-z_{ra})/R$. Thus each trace $g_{ia}$ has its own clock. With $\mathcal R_i$ the receiver rotation, the sum on the requested time grid is

$$
\begin{aligned}
d_{ia}&=(t_{0a}+\tau_i-t_{\rm start})/\Delta t,\qquad
B(x)=\max(1-|x|,0),\\
y[n]&=\sum_{i,a}W_{ia}\sum_{m,k}h_i[k]\,
\mathcal R_i g_{ia}[m]\ B(n-m-k-d_{ia}).
\end{aligned}
$$

The triangular function deposits each sample at the two adjacent times, with zero before the native window and no wraparound. `start_time_s` defaults to the earliest node start before rupture delays. `sampling_num` defaults to the native record length. The requested end must lie within every delayed record. Extend the library window if delayed arrivals or filter tails fall outside it. Accumulation uses double precision before conversion to `float32`.

Check convergence by refining the library and the source cells separately. Check the time step against the highest retained frequency and the shortest rise time. A one-cell point at a grid node without a delay or filter should reproduce its point reader on the native clock.
