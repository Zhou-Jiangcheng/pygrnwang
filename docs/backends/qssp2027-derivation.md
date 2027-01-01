# QSSP2027 mathematical derivation

Start from momentum and mass balance in a self-gravitating Earth and derive the radial equations for each spherical harmonic. Sections 5–6 recover receivers across fluid–solid interfaces and on either side of the source. Section 7 derives the automatic degree estimate and the frequency-dependent stopping test. Section 10 derives the Abel limit at the source depth and the choice of difference order during synthesis. Section 11 derives the disk and Gaussian windows and the midpoint sum for delayed slip on a rectangular fault. Sections 17–19 derive the independent Green functions and the gravity integral for shells with a linear density profile.

Equation and section numbers follow the [full manual](qssp2027.md). See Sections 12–13 there for standalone runs and Python library construction. [Fortran source](https://github.com/Zhou-Jiangcheng/qssp2027)

```{include} qssp2027.md
:start-after: <!-- derivation-start -->
:end-before: <!-- derivation-step -->
```

### Checking the radial momentum row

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

```{include} qssp2027.md
:start-after: <!-- derivation-step -->
:end-before: <!-- derivation-usage -->
```

```{include} qssp2027.md
:start-after: <!-- derivation-supplement -->
```
