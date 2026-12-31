# QSEIS2027 数学推导

从线动量守恒出发，在水平波数域把弹性波分解为 P–SV 和 SH 两组。第 7 节说明同一次源面匹配如何给出多个深度的解，第 10 节将各深度的位移与牵引转换为应力等输出量。

公式和章节编号沿用[完整手册](qseis2027.md)。独立运行与 Python 建库步骤见手册第 13–15 节。 [Fortran 源码](https://github.com/Zhou-Jiangcheng/qseis2027)

```{include} qseis2027.md
:start-after: <!-- derivation-start -->
:end-before: <!-- derivation-overview -->
```

```{include} qseis2027.md
:start-after: <!-- derivation-waves -->
:end-before: <!-- derivation-step -->
```

### 从共享系数到各深度的应力

固定同一批次中的 $(f,k)$ 和基本源 $b$。在同一侧的固体内，将式 (23) 第 $b$ 列的 P–SV 状态记为 $y_{\ell b}$。对该列向震源方向推进一步，利用式 (22) 得

$$
\mathcal P_\ell y_{\ell b}
 =\mathcal P_\ell H_\ell T_\ell\Pi_{\ell+d}B_{\alpha,b}
 =H_{\ell+d}\Pi_{\ell+d}B_{\alpha,b}
 =y_{\ell+d,b}.
$$

因此从源面向外逐层恢复的状态满足原来的传播方程。设其中的水平位移系数和垂直牵引为 $V_{\ell b},Z_{\ell b}$。将 $U'=(Z+\lambda_\ell k V)/\xi_\ell$ 代入体积应变 $U'-kV$，得到式 (34) 中的两个核

$$
\Theta_{\ell b}=\frac{Z_{\ell b}-2\mu_\ell kV_{\ell b}}{\xi_\ell},
\qquad \widehat{\sigma}_{zz,\ell b}=Z_{\ell b},
\qquad \xi_\ell=\lambda_\ell+2\mu_\ell .
$$

这里使用 `qswvint.f` 在接收层取的实弹性参数。即使源系数相同，各深度的状态、材料参数以及距离权重 $J_m(k r_{\ell i})$ 仍可不同。若波数网格或内存预算要求分批，每批都需要各自的源面匹配。

```{include} qseis2027.md
:start-after: <!-- derivation-step -->
:end-before: <!-- derivation-usage -->
```

```{include} qseis2027.md
:start-after: <!-- derivation-supplement -->
```
