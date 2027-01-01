# EDGRN 数学推导

EDGRN 计算点位错引起的静态形变。固定接收深度 $z_r$ 后，对每个震源深度 $z_s$ 和水平距离 $r$，三张表存储合成任意剪切位错所需的径向函数。[EDCMP](edcmp-derivation.md) 恢复方位因子，在 $(r,z_s)$ 上插值，再叠加各断层面元的贡献。

本章推导三张位错表。[EDSTAT2027 FULL](edstat2027.md) 使用六张表，归一化单位和谱窗均有区别。

以下推导依据 [Wang、Lorenzo-Martín 和 Roth（2003）](https://doi.org/10.1016/S0098-3004%2802%2900111-5) 第 2–3 节及附录 A、B。符号、积分权重和文件布局对应 [pygrnwang 附带的 EDGRN 源码](https://github.com/Zhou-Jiangcheng/pygrnwang/tree/main/fortran_src_codes/edgrn2.0_src)。

## 1. 分层半空间中的静力平衡

取右手坐标系，$x$ 向北，$y$ 向东，$z$ 向下，地表为 $z=0$。方位角 $\theta$ 自北向东量取。相对于震源的水平位置为 $(r\cos\theta,r\sin\theta)$，横向单位矢量指向 $\theta$ 增大的方向。

对任意体积 $\Omega$ 写出线动量守恒方程，

$$
\int_\Omega \rho\ddot u_i\,dV
=\int_{\partial\Omega}\sigma_{ij}n_j\,dS
+\int_\Omega f_i\,dV .
$$

用散度定理将表面积分化为体积分，令加速度为零。角动量守恒要求 $\sigma$ 对称。对于各向同性弹性层中的小位移，应变与应力增量满足

$$
\begin{aligned}
\partial_j\sigma_{ij}+f_i&=0,\\
\varepsilon_{ij}&=\tfrac12(\partial_i u_j+\partial_j u_i),\\
\sigma_{ij}&=\lambda\varepsilon_{kk}\delta_{ij}
                  +2\mu\varepsilon_{ij},\\
\mu&=\rho v_s^2,\qquad L=\lambda+2\mu=\rho v_p^2 .
\end{aligned}
$$

重复的笛卡尔指标求和。剪应变采用张量分量。每个均匀层内代入本构关系，得到静态 Navier 方程

$$
\mu\nabla^2\mathbf u+
(\lambda+\mu)\nabla(\nabla\cdot\mathbf u)=-\mathbf f .
$$

随软件提供的程序取 `g0=0`，密度通过弹性模量进入方程。除震源外，焊接界面两侧的位移和以同一法向定义的牵引力 $\mathbf t=\boldsymbol\sigma\mathbf e_z$ 连续。地表牵引力为零，底部半空间内的扰动随深度衰减。

### 从模型节点到均匀层

EDGRN 内部采用国际单位制。同一深度的两行模型参数表示界面两侧的取值。在有厚度的区间内，各参数 $p\in\{\rho,v_p,v_s\}$ 在端点间线性变化。`edgsublay.f` 将区间等分为 $N$ 个子层，取各子层中点处的参数，

$$
N=\max\left(1,\operatorname{nint}\left[
 \max_p\frac{2|p_2-p_1|}{0.05(p_2+p_1)}
\right]\right).
$$

$\operatorname{nint}$ 表示取最近整数。最下层延伸至无穷深。`edglayer.f` 将 $z_s$ 和 $z_r$ 插入界面深度序列，排序并去掉重复深度。恰在界面上时，材料编号 `nno` 指向下侧介质。`edgmain.f` 将非正的 $v_s$ 替换为 $0.01v_p$，因此这样的输入代表剪切模量较小的弹性固体。

## 2. 水平变换与方位阶数

设水平波数为 $k>0$，记 $q=kr$、$\nabla_h=(\partial_x,\partial_y,0)$。EDGRN 使用两个实方位因子 $A$ 和 $B$，$c$ 对应 `ics`，$m$ 对应 `ms`。

| 文件 | 除以振幅后的震源张量 | $m$ | $c$ | $A$ | $B$ |
| --- | --- | --- | --- | --- | --- |
| `.ss` | $M_{xy}/M=M_{yx}/M=1$ | 2 | $-1$ | $\sin 2\theta$ | $\cos 2\theta$ |
| `.ds` | $M_{xz}/M=M_{zx}/M=1$ | 1 | $+1$ | $\cos\theta$ | $\sin\theta$ |
| `.cl` | $\operatorname{diag}(-1/2,-1/2,1)$ | 0 | $+1$ | $1$ | $0$ |

未列出的张量分量为零。对方位角求导有 $A'=-cmB$、$B'=cmA$。记 $\Phi=J_m(q)A$、$\Psi=J_m(q)B$。由贝塞尔方程，

$$
\nabla_h^2\Phi=-k^2\Phi,\qquad
\nabla_h^2\Psi=-k^2\Psi .
$$

用下列矢量谐函数分别表示竖直、水平纵向和水平横向运动，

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

径向闭合关系和方位归一化系数为

$$
\begin{aligned}
\int_0^\infty J_m(kr)J_m(k'r)r\,dr
 &=\frac{\delta(k-k')}{k},\\
N_m=\int_0^{2\pi} A^2\,d\theta&=\pi(1+\delta_{m0}).
\end{aligned}
$$

当 $m>0$ 时，$B$ 有相同的归一化系数。分部积分可得 $\mathbf R$ 和 $\mathbf T$ 与 $\mathbf Z$ 具有相同的闭合关系。由于 $\nabla_h\cdot\mathbf T=0$，纵、横向谐函数正交。例如，

$$
V(k,z)=\frac{1}{N_m}\int_{\mathbb R^2}
\mathbf u\cdot\mathbf R\,dx\,dy .
$$

其余分量按相同方法投影。对一种震源，反变换为

$$
\begin{aligned}
\mathbf u&=\int_0^\infty(U\mathbf Z+V\mathbf R+W\mathbf T)\,k\,dk,\\
\mathbf t&=\int_0^\infty(E\mathbf Z+F\mathbf R+G\mathbf T)\,k\,dk .
\end{aligned}
$$

当 $m=0$ 时，省去 $\mathbf T$ 并令 $W=G=0$。这样，方位归一化系数出现在震源跳跃量中，波数因子 $k$ 则包含在积分测度中。

## 3. 从静力平衡到两组一阶方程

在无源区固定 $k$，以下撇号表示 $\partial_z$。体应变振幅为 $\Theta=U'-kV$。将牵引力分别投影到竖直和水平基矢上得到

$$
\begin{aligned}
E&=\lambda\Theta+2\mu U'=LU'-\lambda kV,\\
F&=\mu(V'+kU),\qquad G=\mu W'.
\end{aligned}
$$

竖直方向的力平衡给出 $E'=kF$。水平应力子块的水平散度为

$$
\begin{aligned}
\nabla_h\cdot\boldsymbol\sigma_{hh}
 &=\lambda\nabla_h(\nabla\cdot\mathbf u)
   +\mu\nabla_h^2\mathbf u_h\\
 &\quad+\mu\nabla_h(\nabla_h\cdot\mathbf u_h).
\end{aligned}
$$

$\mathbf R$ 和 $\mathbf T$ 的系数分别为 $\lambda k\Theta-2\mu k^2V$ 和 $-\mu k^2W$，取相反数即为 $F'$ 和 $G'$。用 $\Theta=(E-2\mu kV)/L$ 消去体应变，并记 $K=\lambda+\mu$，得到两组独立方程，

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

EDGRN 沿用地震学中的名称，将这两组静态方程分别称为 P–SV 和 SH 系统。`edgkern.f` 按 $(U,E,V,F,W,G)$ 的顺序返回 `y(1:6)`。

## 4. 点矩张量与震源面跳跃

设剪切位错的滑动量为 $D$，面积为 $\Delta A$，单位滑动方向 $\mathbf s$ 与单位法向 $\mathbf n$ 满足 $\mathbf s\cdot\mathbf n=0$。震源区内给定的对称应变对体积积分为 $D\Delta A(s_i n_j+n_i s_j)/2$。与震源处弹性张量缩并得

$$
M_{ij}=M(s_i n_j+n_i s_j),\qquad M=\mu_s D\Delta A .
$$

下标 $s$ 表示震源所在层。记 $\delta_h=\delta(x)\delta(y)$、$\delta_s=\delta(z-z_s)$。集中应力释放 $M_{ij}\delta_h\delta_s$ 等价于体力 $f_i=-M_{ij}\partial_j(\delta_h\delta_s)$，由此确定平衡方程中的符号。

### 空间域中的跳跃量

跳跃取**上侧减下侧**，即 $[v]=v(z_s^-)-v(z_s^+)$。位移间断使 $\partial_z u_i$ 中出现 $-[u_i]\delta_s$。将弹性应力分解为正则部分和奇异部分 $S_{ij}\delta_s$。用 $a,b$ 表示水平指标，则

$$
\begin{aligned}
S_{zz}&=-L_s[u_z],\quad S_{az}=-\mu_s[u_a],\\
S_{ab}&=-\lambda_s[u_z]\delta_{ab}.
\end{aligned}
$$

在 $\partial_j\sigma_{ij}=M_{ij}\partial_j(\delta_h\delta_s)$ 中依次比较 $\delta_s'$ 和 $\delta_s$ 的系数，得到

$$
S_{iz}=M_{iz}\delta_h,\qquad
-[t_i]+\partial_a S_{ia}=M_{ia}\partial_a\delta_h .
$$

$[t_i]$ 取两侧正则牵引力之差。由对称性可得 $[t_z]=0$。其余震源项为

$$
\begin{aligned}
[u_z]&=-\frac{M_{zz}}{L_s}\delta_h,\qquad
[u_a]=-\frac{M_{az}}{\mu_s}\delta_h,\\
[t_a]&=\left(\frac{\lambda_s M_{zz}}{L_s}\delta_{ab}
                  -M_{ab}\right)\partial_b\delta_h .
\end{aligned}
$$

### 投影到三组方位谐函数

利用 $\langle\delta_h,g\rangle=g(0)$ 和 $\langle\partial_a\delta_h,g\rangle=-\partial_a g(0)$，只需保留 $J_0(q)=1-q^2/4+\cdots$、$J_1(q)=q/2+\cdots$ 和 $J_2(q)=q^2/8+\cdots$ 的低阶项。记 $C=M/(2\pi)$。

**走滑源 `.ss`。** 在轴线附近，$\Phi\simeq k^2xy/4$，$\Psi\simeq k^2(x^2-y^2)/8$。于是 $\mathbf R_h\simeq k(y,x)/4$，$\mathbf T_h\simeq-\mathbf R_h$。将 $-M(\partial_y,\partial_x)\delta_h$ 投影得

$$
[F]=\frac{M}{\pi}(\partial_y R_x+\partial_x R_y)_{r=0}
=kC,\qquad [G]=-kC .
$$

**倾滑源 `.ds`。** 此时 $\Phi\simeq kx/2$，$\Psi\simeq ky/2$。原点处两个水平检验矢量均为 $\mathbf e_x/2$，位移跳跃给出

$$
[V]=[W]=-C/\mu_s .
$$

**竖直补偿线性矢量偶极源 `.cl`。** 取 $M_{zz}=M$、$M_{xx}=M_{yy}=-M/2$。由于 $\Phi(0)=1$ 且 $\nabla_h\cdot\mathbf R(0)=-k$，用 $N_0=2\pi$ 归一化得

$$
\begin{aligned}
[U]&=-C/L_s,\\
[F]&=kC\left(\frac{\lambda_s}{L_s}+\frac12\right)
=\frac{kC}{2}\left(3-\frac{4\mu_s}{L_s}\right).
\end{aligned}
$$

各类震源未列出的跳跃量均为零。这六个分量由 `edgmoment.f` 的 `sfct(i)` 和 `kpower(i)` 给出，前者乘以 $k$ 的相应次幂即为跳跃量。`edgmain.f` 对三张表均将振幅数值设为 $\mu_s$，对剪切位错对应 $D\Delta A=1\,\mathrm{m^3}$。对 `.cl`，该振幅直接指定 $M_{zz}$。

## 5. 层矩阵与稳定传播

从进入均匀层的界面起算有符号深度增量 $h$。将 $\mathbf y=\mathbf a e^{ph}$ 和 $\mathbf w=\mathbf b e^{ph}$ 代入第 3 节的两组方程，得到特征方程

$$
\det(pI-\mathsf A)=(p^2-k^2)^2,\qquad
\det(pI-\mathsf B)=p^2-k^2 .
$$

SH 系统满足 $W''=k^2W$、$G=\mu W'$。令 $x_h=kh$、$s_h=\sinh(x_h)/x_h$，得到

$$
\mathsf H_{\rm SH}(h)=
\begin{pmatrix}
\cosh x_h & h s_h/\mu\\
\mu k^2h s_h & \cosh x_h
\end{pmatrix}.
$$

P–SV 系统的每个重根只有一个独立特征向量。代入 $(\mathbf a+h\mathbf b)e^{ph}$，得到 $(\mathsf A-pI)\mathbf b=0$ 和 $(\mathsf A-pI)\mathbf a=\mathbf b$。记 $\eta=\mu/K$、$\alpha=2\mu k$，可选取下列特征向量和广义解，

$$
\begin{aligned}
\ell_\pm&=(\pm1,\alpha,1,\pm\alpha)^{\mathsf T},\\
d_\pm&=(1+2\eta,\ \pm\alpha(1+\eta),\ 0,\ \alpha\eta)^{\mathsf T},\\
\mathsf L(h)&=(\ell_+,\ell_-,d_+-x_h\ell_+,d_--x_h\ell_-).
\end{aligned}
$$

其中 $(\mathsf A\mp kI)d_\pm=-k\ell_\pm$。四列分别乘以相应的指数因子，构成基本解矩阵。在 $h=0$ 处消去常系数，得到

$$
\begin{aligned}
\mathsf D(h)&=\operatorname{diag}
(e^{x_h},e^{-x_h},e^{x_h},e^{-x_h}),\\
\mathbf y(h)&=\mathsf H(h)\mathbf y(0),\\
\mathsf H(h)&=\mathsf L(h)\mathsf D(h)\mathsf L(0)^{-1}
=e^{h\mathsf A}.
\end{aligned}
$$

`edgmatrix.f` 和 `edgmatinv.f` 分别给出 $\mathsf L$ 及其逆矩阵。向上传播时取 $h<0$，牵引力的法向约定保持不变。

### 波数与层厚乘积很小时

当 $|x_h|\le10^{-3}$ 时，`edgpsv.f` 将有符号层厚 $h$ 传给 [`edghask.f`](https://github.com/Zhou-Jiangcheng/pygrnwang/blob/main/fortran_src_codes/edgrn2.0_src/edghask.f)。程序用 $1+x_h^2/6+x_h^4/120$ 计算 $s_h$，在 $x_h=0$ 处取 $s_h=1$。

令 $\mathsf N=\mathsf A^2-k^2I$。由 P–SV 系统的特征方程可知 $\mathsf N^2=0$。因此当 $j\ge1$ 时，$(\mathsf A^2)^j$ 的展开式只有 $k^{2j}I$ 和 $j k^{2j-2}\mathsf N$ 两项。在状态向量 $(U,E,V,F)$ 中，$\mathsf A$ 只在 $(U,F)$ 和 $(E,V)$ 两组分量之间产生耦合。因此 $\mathsf A$ 的奇次幂对矩阵元 $H_{14}$、$H_{32}$、$H_{23}$ 和 $H_{41}$ 均无贡献。对偶次幂求和，并利用 $K/L=1/(1+\eta)$，得到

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

$H_{14}$ 将剪切牵引力 $F$ 转换为竖直位移 $U$，单位为 m/Pa。当 $k>0$ 时，它等于 $P/(2\mu k)$。程序使用含乘积 $x_h h$ 的表达式，避免除以 $k$，在 $k=0$ 处直接得到极限值 $H_{14}=0$。$H_{23}$ 将水平位移 $V$ 转换为法向牵引力 $E$，单位为 Pa/m。计算时直接将 $2\mu k$ 乘以无量纲的 $P$。

**均匀层拆分检验。** 在同一均匀层内，$\mathsf H(h_2)\mathsf H(h_1)=\mathsf H(h_1+h_2)$。可在层内插入材料参数完全相同的薄子层，使其中一步进入小 $|kh|$ 分支。保持震源、接收点和积分设置不变，拆分前后的格林函数应在数值误差范围内一致。

### 保持两个 P–SV 解的线性独立性

若传播过程中两个解都由同一增长模态主导，震源匹配方程会趋于病态。当 $|kh|>10^{-3}$ 时，`edgpsv.f` 先将入射的两个基解 $Y$ 变换到模态坐标 $C_0=\mathsf L(0)^{-1}Y$。用 $P_g$ 选出增长模态所在的两行，向下为 $(1,3)$，向上为 $(2,4)$。构造

$$
\begin{aligned}
Q&=\frac{\operatorname{adj}(P_g C_0)}
 {\|C_0^{(1)}\|_2\|C_0^{(2)}\|_2},\qquad w=e^{-|kh|},\\
Y_{\rm out}&=\mathsf L(h)\,[w\mathsf D(h)]\,C_0 Q .
\end{aligned}
$$

这里 $C_0^{(j)}$ 是 $C_0$ 的第 $j$ 列。由伴随矩阵的性质，$P_g C_0 Q$ 是单位阵的标量倍数。因此每列只包含一个增长模态，$w\mathsf D$ 的对角元只取 $1$ 或 $w^2$。沿同一分支已保存的接收点基解也必须右乘 $wQ$，才能与震源处基解共用一组系数。SH 系统相应的缩放因子为标量 $w$。

## 6. 边界条件与震源匹配

自由表面上 $E=F=G=0$。上方的 P–SV 基解从第 1 和第 3 个单位矢量出发，SH 基解从 $(1,0)^{\mathsf T}$ 出发。对于底部固体半空间，静态辐射条件要求解在 $z\to\infty$ 时衰减。下方的 P–SV 基解取 $\mathsf L(0)$ 的第 2 和第 4 列，SH 基解取 $(1,-\mu k)^{\mathsf T}$。

将两侧基解分别传播到震源，记为 $Y_u,Y_l$。对于 P–SV 跳跃矢量 $\mathbf b=([U],[E],[V],[F])^{\mathsf T}$，求解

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

SH 系统采用相同构造，方程只有两行，右端为 $([W],[G])^{\mathsf T}$。两组线性方程均由 `gemp.f` 求解。震源与接收点同深时选取震源平面上侧的解。此处选取的是解的单侧极限，材料参数仍按第 1 节的界面规则选取。

为减少运算量，程序从震源向两端累加 $k|h|$。达到 $\exp(-\sum k|h|)\le10^{-8}$ 时，可用局部衰减解代替更远的层系。若接收点在保留区间外，此波数的贡献取零。这个衰减判据不能保证最终积分达到相同的相对精度。

## 7. 由反变换得到十个径向函数

记 $J=J_m(q)$、$D_m=J'_m(q)$、$P_m=mJ_m(q)/q$，其中撇号表示对自变量求导。两个水平基矢的分量为

$$
\begin{aligned}
(R_r,R_\theta)&=(D_m A,-cP_m B),\\
(T_r,T_\theta)&=(cP_m A,-D_m B).
\end{aligned}
$$

定义 $\mathcal I[g]=\int_0^\infty g(k)\,k\,dk$。以下分量符号表示径向系数。恢复实际场时，$u_\theta,\sigma_{z\theta},\varepsilon_{\theta z},\varepsilon_{r\theta}$ 以及旋度的竖直分量乘以 $B$，下列其余物理分量乘以 $A$。由第 2 节，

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

由谐函数的微分关系可得水平散度 $H$、旋度的竖直分量 $\Omega_z$ 以及竖直位移的径向梯度 $g_r$，

$$
\begin{aligned}
H&=\varepsilon_{rr}+\varepsilon_{\theta\theta}
   =-\mathcal I[kVJ],\\
\Omega_z&=\mathcal I[kWJ],\\
g_r&=\partial_r u_z=\mathcal I[kUD_m].
\end{aligned}
$$

为求剪应变，需分离位移梯度的反对称部分。柱坐标中旋度的竖直分量系数为 $\partial_r u_\theta+(u_\theta+cmu_r)/r$，对应的两个非对角导数之和为 $2\varepsilon_{r\theta}=\partial_r u_\theta-(u_\theta+cmu_r)/r$。因此，当 $r>0$ 时，

$$
\begin{aligned}
\varepsilon_{\theta\theta}&=(u_r+cmu_\theta)/r,\\
\varepsilon_{rr}&=H-\varepsilon_{\theta\theta},\\
\varepsilon_{r\theta}&=\tfrac12\Omega_z-(cmu_r+u_\theta)/r .
\end{aligned}
$$

用**接收层**的弹性模量反解牵引力与应变的关系，

$$
\begin{aligned}
\varepsilon_{zz}&=(\sigma_{zz}-\lambda_r H)/L_r,\\
\varepsilon_{zr}&=\sigma_{zr}/(2\mu_r),\\
\varepsilon_{\theta z}&=\sigma_{z\theta}/(2\mu_r).
\end{aligned}
$$

在远离震源的自由表面，可用这些关系检验结果。两项竖直剪应变均应为零，且 $L_r\varepsilon_{zz}+\lambda_r H=0$。

## 8. 数值积分与同深极限

### 平滑和采样

当竖直间距 $d=|z_s-z_r|$ 非零时，$e^{-kd}$ 使高波数成分衰减。EDGRN 还对需要数值积分的谱进行平滑。设格林函数表的间距为 $\Delta r$ 和 $\Delta z_s$，程序采用

$$
\begin{aligned}
a_0&=\tfrac12\max(\Delta z_s,\Delta r),\\
a(r)&=\max(a_0,0.01d,0.01r),\\
\mathcal I_a[g]&\simeq
 \Delta k\sum_{j=1}^{N_k} k_j e^{-[k_j a(r)]^2}g(k_j),\\
k_j&=j\Delta k .
\end{aligned}
$$

固定 $a$ 时，该权重是二维高斯函数 $e^{-r^2/(4a^2)}/(4\pi a^2)$ 的水平傅里叶变换。因此减小表格间距也可能改变近源响应本身。程序对同一距离处的各个导数核施加相同权重，不对 $a(r)$ 求导。

记 $\mathbf v=(U,V,W)$，下文给出的待扣除常数项为 $\mathbf v_\infty$，未扣除时取零。设最小和最大距离分别为 $r_1,r_2$。`edgwvint.f` 监测

$$
D(k)=k^{3/2}\|\mathbf v-\mathbf v_\infty\|_2
             e^{-[ka(r_1)]^2}.
$$

从 $10^{-8}2\pi/(a_0+d+r_2)$ 起，每次将波数乘以 1.2。当 $D$ 不超过此前最大值的 $10^{-3}$ 时，取当前波数为 $k_{\max}$。给定采样系数 $s$（`wavenumber_sampling_rate`），

$$
\begin{aligned}
\Delta k_*&=\frac{2\pi}{s[a(r_1)+r_2]+d},\\
N_k&=500+\operatorname{nint}(k_{\max}/\Delta k_*),\\
\Delta k&=k_{\max}/N_k .
\end{aligned}
$$

`edgbstab.f` 利用 $2D_m=J_{m-1}-J_{m+1}$ 和 $2P_m=J_{m-1}+J_{m+1}$ 预存 $\sqrt q(J,D_m,P_m)$。按 $2\pi/128$ 的间隔线性插值，再乘 $\sqrt{k/r}$ 即恢复波数权重 $k$。超过 2048 个周期后，程序重复使用末端的一个周期，并修正 $P_m$ 中额外的 $1/q$ 因子。检查收敛性时，先固定网格改变 $s$，再单独加密网格。

### 高波数项的解析积分

当接收深度与某震源深度节点相差不超过 $0.01\Delta z_s$ 时，`edgmain.f` 将 $z_r$ 对齐到该节点。$d=0$ 时，位移谱可能趋于常数，牵引力谱可能随 $k$ 线性增长。程序检查归一化矢量

$$
\mathbf b_k=\left(U,\frac{E}{k\mu_r},V,\frac{F}{k\mu_r},
                    W,\frac{G}{k\mu_r}\right)^{\mathsf T}.
$$

预扫描的初始波数为 $10^{-3}2\pi/(a_0+r_2)$，每次乘以 1.25。扫描上限由前述包络判据确定，此处使用 $a_0$ 和完整的位移谱。若相邻样本在扫描结束时或之前满足 $\|\mathbf b_k-\mathbf b_{\rm prev}\|^2\le10^{-8}\|\mathbf b_k\|^2$，就用当前样本估计 $\mathbf v_\infty$ 和牵引力斜率 $(E,F,G)/k$。否则直接对平滑后的完整谱积分。

接受估计值时，先扣除位移常数项和牵引力线性项，对剩余部分数值积分。在 $r>0$ 处再加回**未经平滑**的解析反变换。可用下列拉普拉斯变换的 Abel 极限推导相应权重，

$$
\mathcal L_m(t)=\int_0^\infty e^{-tq}J_m(q)\,dq
=\frac{(\sqrt{1+t^2}+t)^{-m}}{\sqrt{1+t^2}},
\quad t>0 .
$$

$p=0,1,2$ 时，$(-\partial_t)^p\mathcal L_m(0^+)$ 依次等于 $1,m,m^2-1$。对 $J'_m$ 分部积分，并代入 $P_m=mJ_m/q$，得到以下两组同样按 Abel 极限理解的积分，

$$
\begin{aligned}
\int_0^\infty k(J,D_m,P_m)\,dk
 &=\frac{(m,-1,m)}{r^2},\\
\int_0^\infty k^2(J,D_m,P_m)\,dk
 &=\frac{(m^2-1,-2m,m^2)}{r^3}.
\end{aligned}
$$

例如，$U$ 的常数项对 $u_z$ 和 $g_r$ 的贡献分别为 $mU_\infty/r^2$ 和 $-2mU_\infty/r^3$。这两组权重分别对应 `edgwvint.f` 解析分支中的 `bs` 和 `bs1`。

## 9. 零水平距离与点源奇异性

$r=0$ 且 $z_s\ne z_r$ 时，物理场在轴线上正则。先把第 4 节中的小 $q$ 展开代入第 7 节，再处理含 $1/r$ 的项。定义 $I[X]=\mathcal I_{a(0)}[X]$ 和 $K[X]=I[kX]$。可能非零的分量如下。

**零阶。** 由 $D_0\simeq-q/2$ 可知两个水平正应变相等，

$$
\begin{aligned}
u_z&=I[U],\qquad \sigma_{zz}=I[E],\\
\varepsilon_{rr}&=\varepsilon_{\theta\theta}=-K[V]/2 .
\end{aligned}
$$

**一阶。** $D_1,P_1\to 1/2$。分别取 $(a_r,a_\theta;X,Y)=(u_r,u_\theta;V,W)$ 和 $(\sigma_{zr},\sigma_{z\theta};F,G)$，则

$$
\begin{aligned}
a_r&=I[X+cY]/2,\qquad a_\theta=-c a_r,\\
g_r&=K[U]/2 .
\end{aligned}
$$

**二阶。** $D_2,P_2\simeq q/4$，轴线上位移消失，面内应变仍可为有限值，

$$
\begin{aligned}
\varepsilon_{rr}&=K[V+cW]/4,\\
\varepsilon_{\theta\theta}&=-\varepsilon_{rr},\qquad
\varepsilon_{r\theta}=-c\varepsilon_{rr}.
\end{aligned}
$$

最后按第 7 节将竖直牵引力换成应变。轴线上的方位角可以任取，比较极限时应恢复方位因子，并旋转到同一笛卡尔坐标系。

当 **$r=0$ 且 $z_s=z_r$** 时，理想点源具有奇异性。解析分支跳过该节点，保留初始化的零值，直接积分分支则可能得到平滑后的值。若起始距离为零，接收深度又在前述容差内与某震源节点重合，`edcgrn.f` 会在该深度用第二个距离节点的数值替换第一个。替代值依赖网格间距，不能将重合节点的结果解释为真实的自应力。

## 10. 格林函数表的读取

每个接收深度对应 `edgrn.ss`、`edgrn.ds` 和 `edgrn.cl` 三个文本文件。跳过注释行后，三张表的首行均为以下九个数，

$$
n_r,\ r_1,\ r_2,\ n_z,\ z_{s1},\ z_{s2},\ z_r,\ \lambda_r,\ \mu_r .
$$

长度以米计，弹性模量以帕计。震源深度为外循环，距离为内循环。下标从 1 开始时，第 $(i_z-1)n_r+i_r$ 条数据记录对应选定的深度和距离。`.ss` 和 `.ds` 的列顺序为

$$
\begin{aligned}
1\text{–}5 &:~ u_z,\ u_r,\ u_\theta,\ \varepsilon_{zz},\ \varepsilon_{rr},\\
6\text{–}10 &:~\varepsilon_{\theta\theta},\ \varepsilon_{zr},\
\varepsilon_{r\theta},\ \varepsilon_{\theta z},\ g_r .
\end{aligned}
$$

`.cl` 因轴对称性省去第 3、8 和 9 列。该文件的表头把位移标为 `cm`，但 `edgmain.f` 写出同一位移数组时未作单位转换，`edcgrn.f` 直接按米读取。应变和位移梯度均无量纲。EDGRN 用双精度计算积分核，数据行以 `E14.6` 格式写出。

### 公式与程序的对应关系

| 计算阶段 | Fortran 子程序 | 结果 |
| --- | --- | --- |
| 模型与几何（第 1 节） | `edgmain`、`edgsublay`、`edglayer` | 均匀子层和深度索引 |
| 谱域震源（第 2–4 节） | `edgmoment`、`edgkern` | 方位阶数、对称性和震源跳跃量 |
| 层间传播（第 5 节） | `edgmatrix`、`edgmatinv`、`edghask` | 模态基和层传播矩阵 |
| 震源匹配（第 6 节） | `edgpsv`、`edgsh`、`gemp` | 接收点位移谱和牵引力谱 |
| 反变换（第 7–9 节） | `edgbstab`、`edgwvint` | 径向函数及其轴线极限 |
| 表格交接（第 10 节） | `edgmain`、`edcgrn` | 共用网格、接收层模量和数据行 |

继续阅读 [EDCMP 震源合成推导](edcmp-derivation.md)或[静态计算示例](edgrn-edcmp.md)。
