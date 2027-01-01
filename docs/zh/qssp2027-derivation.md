# QSSP2027 数学推导

从自重力地球的动量守恒与质量守恒出发，推导球谐展开后的径向方程。第 5–6 节说明在流固界面和源面两侧如何恢复各接收点的状态。第 7 节推导球谐度的自动估算和逐频率截断判据，第 10 节推导同深度点源的 Abel 极限和合成时差分阶数的选择。第 11 节推导球冠和高斯源窗，以及矩形断层破裂的时延求积公式。第 17–19 节推导独立格林函数的数目和线性密度球壳的重力积分。

公式和章节编号沿用[完整手册](qssp2027.md)。独立运行与 Python 建库步骤见手册第 12–13 节。 [Fortran 源码](https://github.com/Zhou-Jiangcheng/qssp2027)

```{include} qssp2027.md
:start-after: <!-- derivation-start -->
:end-before: <!-- derivation-step -->
```

### 逐项核对径向动量方程

以式 (12) 的第二行为例。由式 (11) 得 $r\Phi'=x_6-(\ell+1)x_5+\gamma x_1$。代入式 (A12)，其中的 $\gamma x_1$ 正好消去。再用式 (A14) 消去应力迹，得到

$$
r b_r=x_6-(\ell+1)x_5+\frac{g}{r}(4x_1-Lx_3),
\qquad
r^2 S=2Ax_2+2B(2x_1-Lx_3).
$$

将式 (A13) 乘以 $r$，代入 $x_2=r^2E$ 和 $x_4=r^2F$，把弹性、惯性与引力项分开写为

$$
\begin{aligned}
r x_2'={}&2Ax_2+2B(2x_1-Lx_3)+Lx_4-\rho\omega^2r^2x_1\\
 &-\rho gr(4x_1-Lx_3)+\rho r^2[(\ell+1)x_5-x_6].
\end{aligned}
$$

合并 $x_1$ 和 $x_3$ 的系数就得到第二行。这里有两个不同来源的半径因子。式 (A11) 中的球面散度含 $1/r$，乘以面积因子 $r^2$ 后留下 $r$。再乘一次 $r$ 是为了把径向导数写成 $d/d\ln r$。

```{include} qssp2027.md
:start-after: <!-- derivation-step -->
:end-before: <!-- derivation-usage -->
```

```{include} qssp2027.md
:start-after: <!-- derivation-supplement -->
```
