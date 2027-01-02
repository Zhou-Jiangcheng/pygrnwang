# EDSTAT2027 数学推导

两种分层算法都从静力平衡方程出发。SHEAR 按单位位错体积建表，FULL 按单位地震矩和单位力建表。在均匀半空间中，OKADA 可直接解析计算剪切位错产生的形变。

[使用指南](edstat2027.md) · [Fortran 源码](https://github.com/Zhou-Jiangcheng/edstat2027) · [有限断层合成](finite-fault.md)

[分层传播](#edstat-kernels) → [矩张量与单力](#edstat-full) → [剪切位错](#edstat-shear) → [解析解](#edstat-okada) → [程序对照与检验](#edstat-code)

(edstat-kernels)=
## 静力平衡与 SHEAR 格林函数

SHEAR 计算点位错引起的静态形变。固定接收深度 $z_r$ 后，对每个震源深度 $z_s$ 和水平距离 $r$，三张表存储合成任意剪切位错所需的径向函数。[剪切位错合成](#edstat-shear) 恢复方位因子，在 $(r,z_s)$ 上插值，再叠加各断层面元的贡献。

以下推导依据 [Wang、Lorenzo-Martín 和 Roth（2003）](https://doi.org/10.1016/S0098-3004%2802%2900111-5) 第 2–3 节及附录 A、B。符号、积分权重和文件布局对应 `fortran_src_codes/edstat2027_src`。

### 1. 分层半空间中的静力平衡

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

#### 从模型节点到均匀层

SHEAR 内部采用国际单位制。同一深度的两行模型参数表示界面两侧的取值。在有厚度的区间内，各参数 $p\in\{\rho,v_p,v_s\}$ 在端点间线性变化。`edgsublay.f` 将区间等分为 $N$ 个子层，取各子层中点处的参数，

$$
N=\max\left(1,\operatorname{nint}\left[
 \max_p\frac{2|p_2-p_1|}{0.05(p_2+p_1)}
\right]\right).
$$

$\operatorname{nint}$ 表示取最近整数。最下层延伸至无穷深。`edglayer.f` 将 $z_s$ 和 $z_r$ 插入界面深度序列，排序并去掉重复深度。恰在界面上时，材料编号 `nno` 指向下侧介质。`edbuild.f` 将非正的 $v_s$ 替换为 $0.01v_p$，因此这样的输入代表剪切模量较小的弹性固体。

### 2. 水平变换与方位阶数

设水平波数为 $k>0$，记 $q=kr$、$\nabla_h=(\partial_x,\partial_y,0)$。SHEAR 使用两个实方位因子 $A$ 和 $B$，$c$ 对应 `ics`，$m$ 对应 `ms`。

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

(edstat-systems)=

### 3. 从静力平衡到两组一阶方程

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

SHEAR 沿用地震学中的名称，将这两组静态方程分别称为 P–SV 和 SH 系统。`edgkern.f` 按 $(U,E,V,F,W,G)$ 的顺序返回 `y(1:6)`。

### 4. 点矩张量与震源面跳跃

设剪切位错的滑动量为 $D$，面积为 $\Delta A$，单位滑动方向 $\mathbf s$ 与单位法向 $\mathbf n$ 满足 $\mathbf s\cdot\mathbf n=0$。震源区内给定的对称应变对体积积分为 $D\Delta A(s_i n_j+n_i s_j)/2$。与震源处弹性张量缩并得

$$
M_{ij}=M(s_i n_j+n_i s_j),\qquad M=\mu_s D\Delta A .
$$

下标 $s$ 表示震源所在层。记 $\delta_h=\delta(x)\delta(y)$、$\delta_s=\delta(z-z_s)$。集中应力释放 $M_{ij}\delta_h\delta_s$ 等价于体力 $f_i=-M_{ij}\partial_j(\delta_h\delta_s)$，由此确定平衡方程中的符号。

#### 空间域中的跳跃量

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

#### 投影到三组方位谐函数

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

各类震源未列出的跳跃量均为零。这六个分量由 `edgmoment.f` 的 `sfct(i)` 和 `kpower(i)` 给出，前者乘以 $k$ 的相应次幂即为跳跃量。`edbuild.f` 对三张表均将振幅数值设为 $\mu_s$，对剪切位错对应 $D\Delta A=1\,\mathrm{m^3}$。对 `.cl`，该振幅直接指定 $M_{zz}$。

### 5. 层矩阵与稳定传播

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

#### 波数与层厚乘积很小时

当 $|x_h|\le10^{-3}$ 时，`edgpsv.f` 将有符号层厚 $h$ 传给 `edghask.f`。程序用 $1+x_h^2/6+x_h^4/120$ 计算 $s_h$，在 $x_h=0$ 处取 $s_h=1$。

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

#### 保持两个 P–SV 解的线性独立性

若传播过程中两个解都由同一增长模态主导，震源匹配方程会趋于病态。当 $|kh|>10^{-3}$ 时，`edgpsv.f` 先将入射的两个基解 $Y$ 变换到模态坐标 $C_0=\mathsf L(0)^{-1}Y$。用 $P_g$ 选出增长模态所在的两行，向下为 $(1,3)$，向上为 $(2,4)$。构造

$$
\begin{aligned}
Q&=\frac{\operatorname{adj}(P_g C_0)}
 {\|C_0^{(1)}\|_2\|C_0^{(2)}\|_2},\qquad w=e^{-|kh|},\\
Y_{\rm out}&=\mathsf L(h)\,[w\mathsf D(h)]\,C_0 Q .
\end{aligned}
$$

这里 $C_0^{(j)}$ 是 $C_0$ 的第 $j$ 列。由伴随矩阵的性质，$P_g C_0 Q$ 是单位阵的标量倍数。因此每列只包含一个增长模态，$w\mathsf D$ 的对角元只取 $1$ 或 $w^2$。沿同一分支已保存的接收点基解也必须右乘 $wQ$，才能与震源处基解共用一组系数。SH 系统相应的缩放因子为标量 $w$。

(edstat-matching)=

### 6. 边界条件与震源匹配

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

为减少运算量，程序从震源向两端累加 $k|h|$。达到 $\exp(-\sum k|h|)\le10^{-15}$ 时，可用局部衰减解代替更远的层系。若接收点在保留区间外，此波数的贡献取零。这个衰减判据不能保证最终积分达到相同的相对精度。

### 7. 由反变换得到十个径向函数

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

(edstat-smoothing)=

### 8. 数值积分与同深极限

#### 波数采样与远场应力

设 $d=|z_s-z_r|$，距离范围为 $[r_1,r_2]$，$g$ 为包含贝塞尔函数的某个汉克尔积分核。数值积分部分采用

$$
\begin{aligned}
 a_0&=\tfrac12\max(\Delta z_s,\Delta r),\\
 a_{\rm FULL}(r)&=\max(a_0,0.001r),\\
 a_{\rm SHEAR}(r)&=\max(a_0,0.01d,0.01r),\\
 F(k)&=k\,e^{-[ka(r)]^2}g(k).
\end{aligned}
$$

当 $a$ 固定时，高斯窗等价于在水平面上与 $\exp[-|\mathbf x|^2/(4a^2)]/(4\pi a^2)$ 卷积。程序对各导数核施加相同的窗，不对 $a(r)$ 求导。改变网格间距会改变近源平滑尺度。要单独检验积分精度，应先固定距离和震源深度网格，只改变采样系数 $s$。

**为什么远场更敏感？** 在均匀半空间中，矩张量源和单力源的远场应力主项分别按 $r^{-3}$ 和 $r^{-2}$ 衰减。积分中各振荡项的幅度可能远大于相消后的结果。令 $q=kr$，对 $f(q)=\sqrt q\,J_m(q)$ 以间距 $b$ 作线性插值，其误差主项为

$$
 I_b f-f=\tfrac12 b^2 f''(q)\,\theta(1-\theta)+O(b^3),
 \qquad \theta=q/b-\lfloor q/b\rfloor .
$$

周期因子使贝塞尔振荡与 $2\pi/b$ 的各次谐波混合。原查表间距 $b=2\pi/128$，当整数 $p,l$ 满足 $(128p\pm1)r\,\Delta k\approx2\pi l$ 时，插值误差会同相累积。因此，改变采样系数会移动尖峰。例如 $\Delta k=5.0599158\times10^{-7}$ m$^{-1}$、$(128p-1,l)=(127,9)$ 时，预测的尖峰位置为 879.985 km。

**贝塞尔函数计算。** $0<q<2$ 时直接调用内置贝塞尔函数，轴线上另取解析极限。其余位置由 `edgbstab.f` 在 $t=\operatorname{nint}(4q)/4$ 处展开 $J_m(q)=\sum_j c_j(q-t)^j$。代入 $q^2J_m''+qJ_m'+(q^2-m^2)J_m=0$，得到

$$
\begin{aligned}
 c_{-2}&=c_{-1}=0,\quad c_0=J_m(t),\quad c_1=mc_0/t-J_{m+1}(t),\\
 t^2(j+1)(j+2)c_{j+2}
 & =-(j+1)(2j+1)t\,c_{j+1}\\
 &\quad -(t^2+j^2-m^2)c_j-2tc_{j-1}-c_{j-2}.
\end{aligned}
$$

取 $j=0,\ldots,8$，得到适用于 $|q-t|\le1/8$ 的十次多项式。`edgwvint.f` 用同一展开式计算 $J_m$、导数和 $mJ_m/q$。当 $ka>7$ 时，高斯因子小于 $e^{-49}$，可停止累加。由于 $a\ge0.001r$，保留项均满足 $q\le7000$。

**积分上限与步长。** 令 $\mathbf v=(U,V,W)$，$\mathbf v_\infty$ 为同深度矩张量源扣除的高波数极限，不扣除时取零。程序监测

$$
 D(k)=k^{3/2}\|\mathbf v-\mathbf v_\infty\|_2 e^{-[ka(r_1)]^2}.
$$

从 $10^{-8}2\pi/(a_0+d+r_2)$ 开始，每次将 $k$ 乘以 1.2。当 $D$ 降至扫描过程中最大值的 $10^{-13}$ 时，取该波数为 $k_{\max}$。分层传播衰减阈值为 $10^{-15}$。两项阈值都不能直接作为最终相对误差的上界。将相邻距离按每组 $\max(128\min(n_0,8),\lceil n_r/8\rceil)$ 个节点分组，$n_0$ 为介质细分后的层数，$n_r$ 为距离节点数。每组用其最大距离 $R$ 确定步长

$$
 h_*=\frac{2\pi}{s[a(r_1)+R]+d},\qquad
 N=\max(500,\lceil k_{\max}/h_*\rceil),\qquad h=k_{\max}/N .
$$

**低波数端点校正。** 单力谱可能按 $1/k$ 变化，所以 $F(0)$ 未必为零。令 $\alpha=13/2$，$B_j$ 为伯努利多项式。对中点求和的尾部使用带偏移的欧拉–麦克劳林展开

$$
 h\sum_{j=0}^{\infty} F((j+\alpha)h)
 \sim \int_0^\infty F(k)\,dk -
 \sum_{p=0}^{\infty}\frac{B_{p+1}(\alpha)}{(p+1)!}
 h^{p+1}F^{(p)}(0).
$$

将 $F(t_i h)$ 在零点展开，可逐项抵消光滑积分核的前 16 个端点误差项。用八个节点代替前六个中点，节点和权重满足

$$
 \sum_{i=1}^8 w_i t_i^p=\frac{B_{p+1}(13/2)}{p+1},
 \qquad 0\le p\le15 .
$$

权重之和为六。截断高波数尾部后，程序实际求和为

$$
 h\left[\sum_{i=1}^8 w_i F(t_i h)+
 \sum_{j=6}^{N-1} F((j+1/2)h)\right].
$$

**同时核对符号和幅度。** 取 $\lambda=25.21168$ GPa、$\mu=31.12616$ GPa、$\rho=2700$ kg/m³，接收深度 15 km，源深 14.5 和 15.5 km，沿正北方向取 $r=0,1,\ldots,1000$ km。深度 15.5 km 的纯 NE 矩张量源在 880 km 处应给出 $r^3\sigma_{NE}/M_{NE}\approx+0.159182$。以施加相同水平高斯平滑的 Okada 点源解为参照，取 $s=12$ 时，在 10–1000 km 范围内汇总两个源深、六个单位矩张量和六个应力分量，$r^3\sigma$ 的相对 $L_2$ 误差约为 $1.0\times10^{-7}$。单力源应另用 $r^2\sigma$ 检查采样收敛性。

对单力源，保持材料参数和距离网格不变，改取源深 0.5 和 1.5 km，接收点位于自由表面。对下文的地表载荷互易解作相同的水平高斯平滑。取 $s=12$，汇总 10–1000 km 内三个单位力方向和六个应力分量，$r^2\sigma$ 的相对 $L_2$ 误差约为 $4.0\times10^{-8}$。这两个对照均按各样点的绝对误差平方和与参照值平方和之比开方，不能用于估计单个近零分量的相对误差。

#### 高波数项的解析积分

只有 SHEAR 会把 $z_r$ 对齐到相距不超过 $0.01\Delta z_s$ 的震源深度节点。FULL 保留输入深度。$d=0$ 时，位移谱可能趋于常数，牵引力谱可能随 $k$ 线性增长。程序检查归一化矢量

$$
\mathbf b_k=\left(U,\frac{E}{k\mu_r},V,\frac{F}{k\mu_r},
                    W,\frac{G}{k\mu_r}\right)^{\mathsf T}.
$$

预扫描从 $10^{-3}2\pi/(a_0+r_2)$ 开始，每次乘以 1.25。用 $a_0$ 和完整位移谱计算包络，当包络降至其运行最大值的 $10^{-3}$ 时确定上限 $k_0$。相邻样本若满足 $\|\mathbf b_k-\mathbf b_{\rm prev}\|^2\le10^{-8}\|\mathbf b_k\|^2$，则可用当前样本估计 $\mathbf v_\infty$ 和牵引力斜率 $(E,F,G)/k$。SHEAR 可在扫描中提前接受稳定值。FULL 只在到达 $k_0$ 时判断，避免误用低波数平台。判据未通过时，直接对平滑后的完整谱积分。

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

### 9. 零水平距离与点源奇异性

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

### 10. 格林函数表的读取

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

`.cl` 因轴对称性省去第 3、8 和 9 列。三张表的位移均以米为单位，应变和位移梯度均无量纲。程序用双精度计算积分核，SHEAR 数据行以 `E14.6` 格式写出。

(edstat-full)=
## FULL · 矩张量与单力

### 震源面跳跃条件

取 $x,y,z$ 轴指向北、东、下。记 $L=\lambda+2\mu$，$K=\lambda+\mu$，$\delta=\delta_h\delta_s$，后两项分别为水平点和震源深度上的狄拉克函数。设集中力为 $P$，对称矩张量为 $M$。由静力平衡及各向同性本构关系得到

$$
\begin{aligned}
\varepsilon_{ij}&=(\partial_i u_j+\partial_j u_i)/2,\\
\sigma_{ij}&=\lambda\varepsilon_{kk}\delta_{ij}+2\mu\varepsilon_{ij},\\
\partial_j\sigma_{ij}+P_i\delta-M_{ij}\partial_j\delta&=0,\\
\mu\nabla^2\mathbf u+K\nabla(\nabla\cdot\mathbf u)
&= M\nabla\delta-P\delta .
\end{aligned}
$$

最后一式用于常参数层内。跳跃量取上侧减下侧，位移的垂向导数含 $-[u_i]\delta_s$。奇异应力写成 $S_{ij}\delta_s$，其中 $S_{zz}=-L[u_z]$，$S_{az}=-\mu[u_a]$，$S_{ab}=-\lambda[u_z]\delta_{ab}$，$a,b$ 为水平指标。分别比较深度狄拉克函数的一阶导数项和函数本身的系数，得到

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

这里的 $t_i=\sigma_{iz}$ 是常规牵引力，下标 $s$ 表示震源层。单力直接产生牵引力跳跃，矩张量源还涉及狄拉克函数的导数，可产生位移跳跃。仅改变剪切位错的振幅无法表示单力。

### 投影到六个基本源

FULL 沿用前述 [P–SV 和 SH 方程](#edstat-systems)及[源面匹配条件](#edstat-matching)，各阶位移系数仍记为 $U,V,W$，牵引力系数为 $E,F,G$。此处用 $\chi$ 表示 SHEAR 表中的符号 $c$，下文的 $c$ 表示方位角的余弦。

按接收点所在侧取上方或下方解。利用 $\langle\delta_h,g\rangle=g(0)$ 和 $\langle\partial_a\delta_h,g\rangle=-\partial_a g(0)$ 投影。方位基函数的平方积分在零阶为 $2\pi$，其余为 $\pi$。由 $J_0(x)=1-x^2/4+\cdots$、$J_1(x)=x/2+\cdots$、$J_2(x)=x^2/8+\cdots$，北向单力在两个水平基上的系数均为 $1/(2\pi)$。单位各向同性矩的水平系数为 $(\lambda_s/L_s-1)k/(2\pi)$。记 $C=1/(2\pi)$，全部非零跳跃项如下。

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

### 为什么六张表足以合成九个分量

记 $I=\operatorname{tr}M/3$、$D=(M_{NN}-M_{EE})/2$。减去 $I$ 倍单位矩阵后，剩余部分由垂直补偿偶极 $(M_{DD}-I)\operatorname{diag}(-1/2,-1/2,1)$、水平项 $D\operatorname{diag}(1,-1,0)$ 和三个对称非对角项组成。水平剪切的两种取向按二倍方位角旋转，垂直剪切的两个分量及水平力的两个分量按一倍方位角旋转。方位角自北顺时针为正，记 $c=\cos\theta$、$s=\sin\theta$。纵向和横向权重为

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

前四表按单位 N m 归一化，后两表按单位 N 归一化。非对角分量已同时表示对称位置，无需乘二。若再乘震源层剪切模量会造成量纲错误。SHEAR 分支的三表按单位位错体积计算，$M_0=\mu_s D_{\rm slip}\,\Delta A$。剪切位错的矩张量为 $M_0(\mathbf b\mathbf n^T+\mathbf n\mathbf b^T)$，滑动方向与法向量正交使其迹为零，因此原来五种位错机制不能恢复各向同性项。

### 逆变换、轴线极限和输出量

记 $J=J_m(x)$，$x=kr$，$H=mJ/x$，$\mathcal I[g]=\int_0^\infty g\,k\,dk$。以下 $J'$ 表示对 $x$ 求导。将两个水平梯度投影到极坐标基，得到径向系数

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

弹性参数的下标 $r$ 表示接收层。正应变和 $e_{rz}$ 乘 $p$，$e_{r\theta},e_{\theta z}$ 乘 $q$。垂直位移水平梯度为 $(p g_r,-\chi m qZ/r)$。一阶量满足 $Z/r\to g_r(0)$，二阶量满足 $Z=O(r^2)$，零阶量不依赖方位角。轴线上直接使用这些极限。FULL 模式的距离网格由零开始时，二阶垂直位移在首格使用 $(r/\Delta r)^2 Z(\Delta r)$，其余量按距离和源深双线性插值。若两方向的格内分数为 $a,b$，四角权重为 $(1-a)(1-b),a(1-b),(1-a)b,ab$。

对每一震源先旋转到北、东、下坐标，再叠加。设 $Q$ 将柱坐标分量变换至北东下，$e$ 为加权后的柱坐标应变。由张量变换、胡克定律和剪应变的定义可得

$$
\begin{aligned}
 Q&=\begin{pmatrix}c&-s&0\\s&c&0\\0&0&1\end{pmatrix},\qquad
 \mathbf u=Q(pR,qT,pZ)^{\mathsf T},\\
 \varepsilon&=QeQ^{\mathsf T},\qquad
 \sigma=\lambda_r\operatorname{tr}(\varepsilon)\mathbf 1+2\mu_r\varepsilon,\\
 \tau_a&=\partial_z u_a=2\varepsilon_{az}-\partial_a u_z,\qquad a=N,E .
\end{aligned}
$$

各站记录以北、东坐标开始，单位为米。位移依次为 N、E、D，单位为米。应变和应力依次为 NN、EE、DD、NE、ED、DN。剪应变是张量分量，应力以拉为正，单位为 Pa。倾斜依次为北、东分量，单位为弧度。自由表面上的法向和切向牵引力均为零。注意应力、应变六分量的顺序与输入矩张量不同。

### 分辨率和数值检验

FULL 对单力源和矩张量源均使用上述低波数端点校正。同深度矩张量源可能存在非零的高波数位移常数项。程序确认谱趋于稳定后减去该项，对余项数值积分，再加回常数项的解析逆变换。单力谱不采用这一常数扣除。距离仅为几个网格间隔时，尤其需要同时加密两方向网格并改变采样参数检查收敛。源检点重合时解奇异。FULL 会拒绝使用该奇异节点的插值，包括落在其相邻格内且该节点权重非零的请求。

独立检验利用均匀半空间表面荷载解的互易性。记 $B$ 为地表单位力在 $x=(x_s-x_r,y_s-y_r,h)$ 处引起的位移，$R=|x|$，$d=1-2\nu$，$C_0=4\pi\mu$。地下单力的地表响应为 $G=B^{\mathsf T}$。对**震源坐标**求导得到矩张量响应。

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

检验中用复步长求震源导数，用四阶中心差分求接收点导数。在地表 $\varepsilon_{az}=0$，$\varepsilon_{zz}=-\lambda(\varepsilon_{NN}+\varepsilon_{EE})/L$。震源深度 6 km，八个接收点的距离覆盖 0 至 10 km，两方向网格间距均为 50 m 时，九个单位源中位移、应变、应力和倾斜的最大相对 $L_2$ 误差分别为 0.025%、0.046%、0.047% 和 0.050%。这些数值只适用于该网格和模型。

(edstat-shear)=
## SHEAR · 从断层滑动到形变

以下断层几何中的 $L$ 表示长度，$P$ 表示位错体积（滑动量乘以面积）。前文用这两个符号分别表示弹性模量和外力。式 (1)–(36) 对应剪切位错合成与半空间解析解。

### 断层几何与滑动

取北、东、下右手坐标系 $(x,y,z)$，地表为 $z=0$。断层上边缘的起点为 $\mathbf a=(x_s,y_s,z_s)$。走向角 $\phi$ 自北顺时针量取，倾角 $\delta$ 沿走向右侧从水平面向下量取。程序以度为输入，公式用弧度。沿走向、沿下倾和指向上方的单位法向量分别为

$$
\begin{aligned}
\mathbf t&=(\cos\phi,\sin\phi,0),\\
\mathbf d&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf d\times\mathbf t\\
&=(-\sin\phi\sin\delta,\cos\phi\sin\delta,-\cos\delta).
\end{aligned}
\tag{1}
$$

沿走向和下倾方向分别移动 $l$ 和 $w$，震源位置与滑动矢量为

$$
\begin{aligned}
\boldsymbol\xi(l,w)&=\mathbf a+l\mathbf t+w\mathbf d,\\
\mathbf b&=D\mathbf s,\qquad
\mathbf s=\cos\gamma\,\mathbf t-\sin\gamma\,\mathbf d .
\end{aligned}
\tag{2}
$$

矩形范围为 $0\le l\le L$、$0\le w\le W$。当 $D>0$ 时，滑动角 $\gamma=90^\circ$ 表示上倾滑动。因 $\mathbf t$ 与 $\mathbf d$ 正交归一，面积元为 $dl\,dw$。

### 静力平衡与等效力矩

在动量守恒方程中令加速度为零，得到静力平衡方程。断层面存在位移间断，需从总应变中分出间断带来的奇异应变。以 $\delta_\Sigma$ 表示断层面 $\Sigma$ 上的面狄拉克分布，定义为 $\int_V f\delta_\Sigma\,dV=\int_{\Sigma\cap V}f\,dA$。

$$
\begin{aligned}
\varepsilon_{ij}&=\tfrac12(\partial_j u_i+\partial_i u_j),\\
\varepsilon^*_{ij}&=\tfrac12(b_i n_j+b_j n_i)\delta_\Sigma,\\
\sigma_{ij}&=C_{ijkl}(\varepsilon_{kl}-\varepsilon^*_{kl}),\\
\partial_j\sigma_{ij}&=0 .
\end{aligned}
\tag{3}
$$

各向同性弹性张量为 $C_{ijkl}=\lambda\delta_{ij}\delta_{kl}+\mu(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})$。把震源项移至弹性算子右侧，重复指标表示求和。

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

下标 $s$ 表示震源处介质。纯剪切满足 $\mathbf b\cdot\mathbf n=0$。记 $S_{ij}=s_i n_j+s_j n_i$，则 $\mathrm{tr}\,S=0$，$S:S=2$。面积为 $\Delta A$ 的均匀子断层具有位错体积 $P=D\Delta A$（m³），矩张量 $M=\mu_s P S$（N m），标量矩 $M_0=\sqrt{M:M/2}=\mu_s|P|$。

令 $G_{ki}(\mathbf x,\boldsymbol\xi)$ 为源点 $\boldsymbol\xi$ 处沿 $i$ 方向的单位力在 $\mathbf x$ 产生的第 $k$ 个位移分量。格林函数满足地表零牵引、焊接界面条件及深部衰减条件。将式 (4) 代入格林函数表示式，对分布导数作分部积分，得到

$$
\begin{aligned}
u_k(\mathbf x)&=\int_\Sigma m_{ij}(\boldsymbol\xi)
\,\partial_{\xi_j}G_{ki}(\mathbf x,\boldsymbol\xi)\,dA,\\
\partial_{x_h}u_k&=\int_\Sigma m_{ij}
\,\partial_{x_h}\partial_{\xi_j}G_{ki}\,dA.
\end{aligned}
\tag{5}
$$

第一个导数作用于震源坐标，第二个导数作用于接收坐标。区分这两个导数既能确定双力偶的符号，也使程序可以直接制表保存断层面外的应变。

### 断层面上的中点求积

在分层模型中，设格林函数表的径向步长和震源深度步长为 $\Delta r,\Delta z$。沿下倾方向移动单位长度，水平投影不超过 1，垂直投影为 $\sin\delta$。因此 `edcdisc.f` 取目标步长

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

下标从 1 开始。`idnint` 取最接近的整数，因此实际步长可能大于目标值。每格的权重为 $P_{ij}=D a_l a_w$。令 $K_k=\mu_s S_{ab}\partial_{\xi_b}G_{ka}$，式 (5) 离散为

$$
u_k\simeq\sum_{i=1}^{N_l}\sum_{j=1}^{N_w}
P_{ij}\,K_k(\mathbf x,\boldsymbol\xi_{ij}).
\tag{8}
$$

中点法严格保持均匀滑动的总位错体积 $\sum P_{ij}=DLW$。核光滑时，误差随子断层边长的平方减小。在界面或接收点附近需同时加密两个方向。线源只将输入滑动参数（m²）乘以非零的分段长度。点源输入量的单位已是 m³。多个矩形源的结果线性相加。

### 用三张表表示五个独立震源分量

`edcgrn.f` 读取的 `edgrn.ss`、`edgrn.ds` 和 `edgrn.cl` 具有相同的表头

$$
(n_r,r_1,r_2,n_z,z_1,z_2,z_r,\lambda_r,\mu_r).
\tag{9}
$$

下标 1 和 2 分别代表网格的起点和终点。程序先读取一个震源深度的全部半径，再读取下一深度。EDSTAT2027 检查三张表的网格、观测深度 $z_r$ 和接收层拉梅常数是否一致。长度和弹性模量分别用 m 和 Pa。单位位错体积下，两张剪切源表的每个节点包含十个量，按文件顺序写为

$$
\begin{aligned}
&(u_z,u_r,u_\theta,\varepsilon_{zz},\varepsilon_{rr},\\
&\quad\varepsilon_{\theta\theta},\varepsilon_{zr},
\varepsilon_{r\theta},\varepsilon_{\theta z},\partial_r u_z).
\end{aligned}
\tag{10}
$$

轴对称的 `cl` 表省去 $u_\theta,\varepsilon_{r\theta},\varepsilon_{\theta z}$，对应的震源为 $\mathrm{diag}(-1/2,-1/2,1)$。对式 (4) 中对称、无迹的 $S$ 分解，每个子断层只需五个系数。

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

这就是 `pmoment` 的五个元素。SHEAR 的单位位错体积解已包括源层剪切模量，查表叠加时若再将式 (11) 乘以 $\mu_s$，会重复计入震源刚度。

### 插值与方位角依赖关系

逐一处理子断层与接收点的组合。令 $r=\sqrt{(x-\xi_x)^2+(y-\xi_y)^2}$，$\theta=\operatorname{atan2}(y-\xi_y,x-\xi_x)$。子断层深度为 $z_s'=\xi_z$，归一化网格坐标为

$$
\begin{aligned}
\Delta r&=(r_2-r_1)/(n_r-1),\\
\Delta z&=(z_2-z_1)/(n_z-1),\\
u&=\max(0,(r-r_1)/\Delta r),\\
v&=(z_s'-z_1)/\Delta z .
\end{aligned}
\tag{12}
$$

若 $r>r_2$ 或 $z_s'\notin[z_1,z_2]$，EDSTAT2027 发出警告并跳过该项。当 $r\le r_1$ 时取首个径向节点。记 $i=1+\lfloor u\rfloor$，$j=1+\lfloor v\rfloor$，$a=u-i+1$，$b=v-j+1$。对每个表中物理量 $F$，先沿半径再沿深度作线性插值，得到

$$
\begin{aligned}
F_j(a)&=(1-a)F_{i,j}+aF_{i+1,j},\\
F_{j+1}(a)&=(1-a)F_{i,j+1}+aF_{i+1,j+1},\\
\bar F&=(1-b)F_j(a)+bF_{j+1}(a).
\end{aligned}
\tag{13}
$$

展开后即为代码的 `w00`、`w10`、`w01`、`w11`，四者之和为 1。在上端点，沿该方向下一个节点的权重为零。建表时应在两个方向都留出覆盖实际子断层中心的余量。跨材料界面插值应变可能抹平真实的跳变。

取 $\mathbf e_r=(\cos\theta,\sin\theta,0)$ 和 $\mathbf e_\theta=(-\sin\theta,\cos\theta,0)$。将式 (11) 投影到这两个方向，得到两类剪切源表的径向和切向系数。

$$
\begin{aligned}
A_s&=p_1\sin2\theta+p_4\cos2\theta,\\
B_s&=p_1\cos2\theta-p_4\sin2\theta,\\
A_d&=p_2\cos\theta+p_5\sin\theta,\\
B_d&=p_2\sin\theta-p_5\cos\theta .
\end{aligned}
\tag{14}
$$

例如，$P S_{rr}=A_s-p_3/2$，$P S_{r\theta}=B_s$，$P S_{rz}=A_d$，$P S_{\theta z}=-B_d$。最后一个负号对应 `ds` 表的约定。轴对称项只依赖 $p_3$。两组物理量分别按下式合成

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

当 $r>0$ 时，保持 $r$ 和 $z_s'$ 不变，对式 (15) 第一行求方位导数。由 $A_s'=2B_s$ 和 $A_d'=-B_d$ 得

$$
g_r=\partial_r u_z,\qquad
g_\theta=\frac{2 B_s\bar u_{z,\rm ss}-B_d\bar u_{z,\rm ds}}{r}.
\tag{16}
$$

径向导数 $g_r$ 来自各表最后一列，按式 (15) 加权求和。直接对分段线性插值的位移求导会得到不同的径向导数。

#### 轴线上的倾斜

考虑一个满足 $r=0$ 且 $z_s'\ne z_r$ 的子断层。由于贝塞尔函数满足 $J_m(kr)=O(r^m)$，光滑标量场中方位阶数为 $m$ 的分量从 $r^m$ 阶开始展开，下一项高两阶。因此，三类震源的竖直位移振幅满足

$$
\begin{aligned}
u_{z,\rm ss}&=O(r^2),\\
u_{z,\rm ds}&=D_0 r+O(r^3),\\
u_{z,\rm cl}&=C_0+O(r^2).
\end{aligned}
$$

只有倾滑项在轴线上可能有非零的一阶导数。取 `edgrn.ds` 中首个半径 $r_1=0$ 处的第 10 列和第 7 列。记第 $j$ 个节点的深度为 $\zeta_j=z_1+(j-1)\Delta z$。按式 (13) 的深度权重 $b$ 插值得到径向导数 $D_0$ 和剪应变 $E_0$，

$$
\begin{aligned}
D_j&=(\partial_r u_z)_{\rm ds}(0,\zeta_j),\\
E_j&=(\varepsilon_{zr})_{\rm ds}(0,\zeta_j),\\
D_0&=(1-b)D_j+bD_{j+1},\\
E_0&=(1-b)E_j+bE_{j+1}.
\end{aligned}
$$

式 (16) 中梯度的极限为 $(g_r,g_\theta)=D_0(A_d,-B_d)$。在同一柱坐标系下，倾滑表第 7 列和第 9 列的剪应变振幅在轴线上大小相等、符号相反。按式 (17) 旋转并代入式 (19)，得到该子断层在北、东方向上的贡献，

$$
\begin{aligned}
(\partial_x u_z,\partial_y u_z)&=D_0(p_2,p_5),\\
(\varepsilon_{xz},\varepsilon_{yz})&=E_0(p_2,p_5),\\
(\tau_x,\tau_y)&=(2E_0-D_0)(p_2,p_5).
\end{aligned}
$$

结果与所选方位角无关。在 $r=0$ 处，`edcgrn.f` 取 $\theta=0$，将 `uzr` 和 `uzt` 分别设为 $p_2D_0$ 和 $p_5D_0$，累加应变和梯度后求倾斜。对所有 $r>0$ 的接收点，仍使用式 (13) 的四个权重及式 (16) 的商。网格间距固定时，首段位移插值的斜率可能与表中的导数不同，仅减小查询半径未必能复现轴线值。

**表格的适用范围。** 当 $r_1>0$ 时，首个采样点偏离轴线。当 $r_1=0$ 且 $z_r$ 位于深度网格内，与最近震源深度节点相距不超过 $0.01\Delta z$ 时，EDSTAT2027 用该节点第二个半径处的值替换首个半径处的值。如果起始半径为正，或被替换的节点参与插值，轴线结果只能作为近似。点源与接收点完全重合时，解具有奇性，即使程序返回有限值也不能将其视为物理解。每次调用 `edcgrn` 时，程序仅在首次遇到上述任一情况的轴线源检对时发出警告。

### 直角坐标系中的应变、倾斜与应力

每个子断层需要单独旋转。记 $c=\cos\theta$、$s=\sin\theta$，按 $(r,\theta,z)$ 排列分量，令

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

例如，每格对 $\varepsilon_{xy}$ 的贡献为 $cs(\varepsilon_{rr}-\varepsilon_{\theta\theta})+(c^2-s^2)\varepsilon_{r\theta}$。这里的剪应变是张量分量。由 $2\varepsilon_{iz}=\partial_z u_i+\partial_i u_z$ 得到原本竖直向下的线元的倾斜

$$
\begin{aligned}
\tau_x&=\partial_z u_x=2\varepsilon_{xz}-\partial_xu_z,\\
\tau_y&=\partial_z u_y=2\varepsilon_{yz}-\partial_yu_z .
\end{aligned}
\tag{19}
$$

在断层面外 $\varepsilon^*=0$，将接收层参数代入式 (3)，得到以拉伸为正的应力

$$
\sigma_{ij}=\lambda_r\,\mathrm{tr}(\varepsilon)\delta_{ij}
+2\mu_r\varepsilon_{ij}.
\tag{20}
$$

当 $z_r=0$ 时，`edcoutput.f` 显式将 $\sigma_{zz},\sigma_{yz},\sigma_{zx}$ 置零。固体自由表面还满足 $\tau_i=-\partial_i u_z$，其中 $i=x,y$。若要独立检验地表牵引残差，可由应变文件按式 (20) 重建置零前的应力。

(edstat-okada)=
## OKADA · 均匀半空间解析解

### 从弹性格林张量到四角求和

当 $\lambda,\mu$ 为常数时，算子 $\mathcal L$ 在无限空间的傅里叶表示为 $\mu k^2 I+(\lambda+\mu)\mathbf k\mathbf k^T$，其中 $k=|\mathbf k|$。分别对横向和纵向特征值取倒数，得到

$$
\begin{aligned}
\alpha&=\frac{\lambda+\mu}{\lambda+2\mu},\\
\widehat G^\infty_{ij}
&=\frac{1}{\mu k^2}\left(\delta_{ij}-\alpha\frac{k_i k_j}{k^2}\right).
\end{aligned}
\tag{21}
$$

记 $\mathbf R=\mathbf x-\boldsymbol\xi$、$R=|\mathbf R|$。采用 $\mathcal F^{-1}(k^{-2})=1/(4\pi R)$ 和 $\mathcal F^{-1}(k^{-4})=-R/(8\pi)$，后式可差一个无关常数，作用 $-\nabla^2$ 即可核对。由 $\partial_i\partial_jR=\delta_{ij}/R-R_iR_j/R^3$ 得

$$
G^\infty_{ij}=\frac{1}{8\pi\mu}
\left[(2-\alpha)\frac{\delta_{ij}}R
+\alpha\frac{R_iR_j}{R^3}\right].
\tag{22}
$$

代入式 (5)，利用 $S$ 无迹，得到无限介质中真实震源的贡献

$$
d\mathbf u^\infty=\frac{D\,dA}{8\pi}
\left[
2(1-\alpha)\frac{S\mathbf R}{R^3}
+3\alpha\frac{\mathbf R(\mathbf R^TS\mathbf R)}{R^5}
\right].
\tag{23}
$$

半空间解还需叠加一个无体力场，使其地表牵引抵消式 (23) 产生的牵引。在水平傅里叶域中，以向上为正的 $Z\le0$ 为坐标，向深部衰减的剪切模态正比于 $e^{k_h Z}$。水平与竖直位移耦合使静态特征方程在 $k_h$ 处有二重根，产生额外的 $Z e^{k_h Z}$ 项。因此镜像贡献中除反射项外还包含乘以观测高度的项。[Okada（1992）式 1–3 和表 2–9](https://www.bosai.go.jp/e/pdf/Okada_1992_BSSA.pdf) 给出了这些项的解析结果。以下仅展开 EDSTAT2027 使用的两个剪切分量。

`okada.f` 将北、东、下坐标变换为沿走向、水平指向走向左侧、向上的局部坐标。取 $h=z_s$，有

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

断层沿走向的范围为 $l\in[0,L]$，**上倾**坐标范围为 $b\in[-W,0]$。以下取 $s=\sin\delta$、$c=\cos\delta$。真实源用 $D_+=h+Z$，镜像源用 $D_-=h-Z$。在任一角点，对两种 $D_\pm$ 分别计算

$$
\begin{aligned}
\xi&=X-l,\quad \eta=Yc+D_\pm s-b,\\
q&=Ys-D_\pm c,\quad R=\sqrt{\xi^2+\eta^2+q^2},\\
y'&=\eta c+q s,\quad d=\eta s-q c .
\end{aligned}
\tag{25}
$$

若被积函数为 $\partial_\xi\partial_\eta F$，则 $\partial_l=-\partial_\xi$ 和 $\partial_b=-\partial_\eta$ 的两个负号相消。对均匀滑动连续两次应用微积分基本定理，得到精确的面积积分

$$
\begin{aligned}
[F]&=F(0,-W)-F(L,-W)\\
&\quad-F(0,0)+F(L,0).
\end{aligned}
\tag{26}
$$

式 (26) 中 $F$ 的参数是 $(l,b)$。例如在连续分支上，$\partial_\eta\log(R+\eta)=1/R$，$\partial_\xi\partial_\eta\arctan(\xi\eta/(qR))=q/R^3$。由这些积分和相应的导数得到以下对数、角度和有理函数。

### DC3D 的剪切源原函数

记 $T$ 为从倾斜坐标系到局部坐标系的旋转，$J$ 将旋转后的竖直分量反号。下标 $+$ 与 $-$ 分别表示在式 (25) 中取 $D_+$ 和 $D_-$。以 $k=s,d$ 分别表示走滑、倾滑，局部坐标中的单位滑动函数为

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

$A,B,C$ 分别对应 `UA`、`UB`、`UC`。当 $Z=0$ 时，位移中的两个 $A$ 项相消，$ZC$ 项也为零，但后者的竖直导数仍有贡献。辅助量由 `DCCON0` 和 `DCCON2` 计算。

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

当 $c\ne0$ 时取 $V=\sqrt{\xi^2+q^2}$，计算

$$
\begin{aligned}
I_3&=\frac{y'c/H-L_\eta+s\log H}{c^2},\\
B_*&=\frac{\eta(V+qc)+V(R+V)s}{\xi(R+V)c},\\
I_4&=\frac{\xi sc/H+2\arctan B_*}{c^2}.
\end{aligned}
\tag{30}
$$

该分支在 $\xi=0$ 时取 $I_4=0$。若 $|c|<10^{-6}$，程序改取 $c=0$、$s=\operatorname{sgn}(s)$，并使用直立断层极限

$$
I_3=\tfrac12(\eta/H+y'q/H^2-L_\eta),\qquad
I_4=\frac{\xi y'}{2H^2}.
\tag{31}
$$

两种情况都取 $I_1=-\xi c/H-sI_4$、$I_2=\log H+sI_3$。其余剪切源原函数为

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

式 (14) 的标量方位权重与式 (29)–(35) 的矢量原函数分别用于两条独立路径。当 $q=0$ 时，`DCCON2` 取 $\Theta=0$。在 $R+v$ 趋于零的负向延长线上，成对角点公式中改用 $-\log(R-v)$，相应 $P_v,K_v$ 置零。这些约定适用于组合后的角点差分。

### 空间导数、点源与线源

固定震源坐标，对式 (25)–(27) 求导。任意分量 $f(\xi,\eta,q,Z)$ 满足

$$
\begin{aligned}
\partial_X f_\pm&=f_\xi,\\
\partial_Y f_\pm&=c f_\eta+s f_q,\\
\partial_Z f_\pm&=\pm(s f_\eta-c f_q)+f_{Z,\rm explicit}.
\end{aligned}
\tag{36}
$$

特别地，$\partial_Z(ZJT C_-)=JT C_-+ZJT\partial_Z C_-$。若 $H^{\rm loc}_{ij}=\partial_j u_i^{\rm loc}$，则程序用 $\mathbf u=O^T\mathbf u^{\rm loc}$ 和 $H=O^T H^{\rm loc}O$ 转回北、东、下坐标。$H$ 的对称部分为应变，$(H_{xz},H_{yz})$ 给出倾斜。应力仍由式 (20) 计算。

保持 $P=DLW$ 不变并令 $L,W$ 趋于零，面积平均核收敛于源点的核值。故在式 (27) 中将 $D[F_k]$ 替换为 $l=b=0$ 处的 $P\,\partial_\xi\partial_\eta F_k$，即得点源位移。`DC3D0` 以 $(P\cos\gamma,P\sin\gamma,0,0)$ 为四个源强参数，直接求此极限。对于线源，`okada.f` 将缺失的边长取为另一边长的 $10^{-6}$ 倍，再用输入滑动参数除以此小量，保持总位错体积不变。

接收点与点源重合或落在断层边缘时，子程序可能返回 `IRET=1` 及零分量，外层仍继续叠加。这种零值不能解释为真实响应为零。Okada 接口的输入和返回量为单精度，内部表达式和 EDSTAT2027 的结果累加使用双精度。

(edstat-code)=
## 公式、程序与检验

### 分层传播与 SHEAR 建表

| 计算阶段 | Fortran 子程序 | 结果 |
| --- | --- | --- |
| 模型与几何（第 1 节） | `edbuild`、`edgsublay`、`edglayer` | 均匀子层和深度索引 |
| 谱域震源（第 2–4 节） | `edgmoment`、`edgkern` | 方位阶数、对称性和震源跳跃量 |
| 层间传播（第 5 节） | `edgmatrix`、`edgmatinv`、`edghask` | 模态基和层传播矩阵 |
| 震源匹配（第 6 节） | `edgpsv`、`edgsh`、`gemp` | 接收点位移谱和牵引力谱 |
| 反变换（第 7–9 节） | `edgbstab`、`edgwvint` | 径向函数及其轴线极限 |
| 表格交接（第 10 节） | `edbuild`、`edcgrn` | 共用网格、接收层模量和数据行 |

### FULL 与共用子程序

| 文件 | 作用 |
| --- | --- |
| `edstat2027.f`、`edbuild.f`、`edsynth.f` | 读取公共配置，按任务顺序建表与合成。 |
| `edgsublay.f`、`edglayer.f` | 细分渐变层，插入震源面和接收面。 |
| `edgmoment.f` | 设置六类震源跳跃向量及波数幂。 |
| `edghask.f`、`edgpsv.f`、`edgsh.f`、`edgkern.f` | 对两组方程作分层传播，在震源面匹配。 |
| `edgwvint.f` | 计算汉克尔逆变换和轴线极限。 |
| `edcfull.f` | 六表插值、角谐波加权和坐标旋转。 |
| `edcdisc.f`、`edcgrn.f`、`okada.f` | 离散剪切位错或使用解析解。 |
| `edcoutput.f` | 按本构关系算应力，写出四类物理量。 |

### 位错合成与一致性检验

| 文件或子程序 | 功能 | 对应公式 |
| --- | --- | --- |
| `edsynth.f` | 读入离散台站、剖面或网格，选择介质模型 | (1)–(2)、(9)、(24) |
| `edcdisc.f` | 确定子断层中心与五个震源权重 | (1)–(2)、(6)–(8)、(11) |
| `edcgrn.f` | 读表、插值、叠加、旋转并求倾斜 | (9)–(19) |
| `okada.f`、`dc3d.f`、`dc3d0.f` | 转到断层坐标系，求解析解和导数，再转回原坐标系 | (21)–(36) |
| `edcoutput.f` | 将应变转为应力并按选项输出 | (19)–(20) |

可用 $\phi=\gamma=0$、$\delta=90^\circ$ 的直立走滑断层检验方位权重。式 (11) 只留下 $p_1=P$。在子断层正北方向，式 (14) 给出 $A_s=0$、$B_s=P$，式 (15) 只保留切向组。滑动反号时各项响应均应反号。

检验均匀模型时，应在两条 Fortran 路径中设置相同的矩形源，或设置相同位置和位错体积的点源。 应避开断层边缘，检查运行警告，并分别改变表格间距和断层离散尺度。

(edstat-axis)=
### 轴线倾斜的独立检验

在均匀半空间的自由表面放置接收点，正下方深度 $h>0$ 处设一个点源。令 $h$ 与震源深度节点重合。对单位位错体积的 $xz$ 分量，`DC3D0` 给出的未平滑竖直位移径向振幅为

$$
u_{z,\rm ds}(r)=\frac{3h^2r}{2\pi(r^2+h^2)^{5/2}}.
$$

自由表面的剪切牵引力为零，因此 $E_0=0$。在 $r=0$ 处求导得到 $D_0=3/(2\pi h^3)$，故平滑前的两个倾斜分量为 $-3(p_2,p_5)/(2\pi h^3)$。

直接与 SHEAR 比较时，需考虑轴线上的高斯平滑半径 $a_*=\max(\Delta r/2,\Delta z/2,0.01h)$。上式的径向振幅可由算子 $-h\,\partial_r$ 作用于 $h/[2\pi(r^2+h^2)^{3/2}]$ 得到，后者的水平傅里叶变换为 $e^{-kh}$。将波数谱乘以 $e^{-(ka_*)^2}$，利用 $J_1'(0)=1/2$ 并令 $t=kh$，得到平滑后的参考导数

$$
D_{\rm smooth}=\frac{1}{4\pi h^3}
\int_0^\infty t^3 e^{-t-(a_* t/h)^2}\,dt .
$$

用该值代替 $D_0$ 即可检验平滑后的表格。即使同时减小两个方向的网格间距，平滑半径仍不小于 $0.01h$。详见[平滑与数值积分](#edstat-smoothing)。

分层算法依据 [Wang、Lorenzo-Martín 与 Roth（2003）](https://doi.org/10.1016/S0098-3004%2802%2900111-5)。[日本防灾科研所 DC3D 和 DC3D0 说明](https://www.bosai.go.jp/information/dc3d_e.html)给出了通用解析解的震源约定与补充推导。
