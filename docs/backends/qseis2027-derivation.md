# QSEIS2027 mathematical derivation

Start with linear momentum balance and separate the P–SV and SH systems in horizontal wavenumber space. Section 7 shows how one source match determines the field at several depths. Section 10 converts local displacement and traction into stress and other observables.

Equation and section numbers follow the [full manual](qseis2027.md). See Sections 13–15 there for standalone runs and Python library construction. [Fortran source](https://github.com/Zhou-Jiangcheng/qseis2027)

```{include} qseis2027.md
:start-after: <!-- derivation-start -->
:end-before: <!-- derivation-overview -->
```

```{include} qseis2027.md
:start-after: <!-- derivation-waves -->
:end-before: <!-- derivation-step -->
```

### From shared coefficients to stress at each depth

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

```{include} qseis2027.md
:start-after: <!-- derivation-step -->
:end-before: <!-- derivation-usage -->
```

```{include} qseis2027.md
:start-after: <!-- derivation-supplement -->
```
