# QSEIS2027 数学推导

从线动量守恒出发，在水平波数域把弹性波分解为 P–SV 和 SH 两组。第 7 节说明同一次源面匹配如何给出多个深度的解，第 10 节将各深度的位移与牵引转换为应力等输出量。

[使用指南](qseis2027.md) · [Fortran 源码](https://github.com/Zhou-Jiangcheng/qseis2027) · [有限断层合成](finite-fault.md)

[波动方程](#qseis-waves) → [分层传播与震源](#qseis-propagation) → [积分与应力](#qseis-integration) → [面源](#qseis-finite) → [程序对照与文献](#qseis-code)

(qseis-waves)=
## 波动方程与分层模型

### 1  多接收深度格林函数

同一震源下，接收点从地表移至断层深处，传播所经过的材料和界面也随之改变。只把地表结果的深度标签改掉，无法得到地下应力。QSEIS2027 在每个频率与水平波数上求解满足上下边界条件的位移与牵引，再在各接收点恢复状态。

设震源深度为 $z_s$，第 $j$ 个接收深度为 $z_j$，第 $i$ 道的计算距离为 $r_{ji}$。对第 $b$ 个单位源，物理量 $a$ 的格林函数可分解为

$$
G_{ab}(r_{ji},z_j,t)=\mathcal F^{-1}\!\left[W(f)\int_0^\infty \mathcal H_{a,j}(k,r_{ji})\,Y_b(z_j;k,f)\,k\,dk\right].\tag{1}
$$

$Y_b$ 是六维谱状态，$\mathcal H$ 包含贝塞尔函数、空间平滑及从状态到物理量的变换，$W$ 为源谱。时间归算、仪器响应及数值修正在后文展开。共享部分是边界基底的推进和源面匹配。接收深度、距离、材料、积分以及逆变换仍进入各自的结果。

### 1A  从动量守恒到弹性波方程

在无初始扰动的参考构形上考虑小位移 $u_i(x,t)$。取任意材料体 $V$，外法向为 $n_j$，体力密度为 $b_i$，单位为 N/m³。牵引按拉伸为正，$t_i=\sigma_{ij}n_j$。重复空间下标求和，时间上两点表示二阶导数。

$$
\int_V\rho\ddot u_i\,dV=\int_{\partial V}\sigma_{ij}n_j\,dA+\int_V b_i\,dV.\tag{1a}
$$

散度定理把表面力改写成体积分。由于体积任意，积分核在光滑区域逐点相等。无体偶力时，角动量守恒还给出应力对称性。

$$
\rho\ddot u_i=\partial_j\sigma_{ij}+b_i,\qquad \sigma_{ij}=\sigma_{ji}.\tag{1b}
$$

#### 从形变到应力

相邻质点的间距由 $dx$ 变为 $dx+du$。舍去位移梯度的二阶小量，距离平方的改变量只依赖对称部分。各向同性线弹性把体积和剪切响应分别编码到两个拉梅参数中。

$$
\begin{aligned}|dx+du|^2-|dx|^2&\simeq2\varepsilon_{ij}dx_i\,dx_j,\quad \varepsilon_{ij}=\tfrac12(\partial_i u_j+\partial_j u_i),\\ \Theta&=\varepsilon_{kk}=\partial_k u_k,\qquad \sigma_{ij}=\lambda\Theta\delta_{ij}+2\mu\varepsilon_{ij}.\end{aligned}\tag{1c}
$$

先保留系数的空间变化，再仅在均匀子层内把它们移出导数。交换光滑位移的偏导次序，得到弹性波方程。

$$
\begin{aligned}\rho\ddot u_i-b_i&=\partial_i(\lambda\Theta)+\partial_j[\mu(\partial_i u_j+\partial_j u_i)]\\ &=\lambda\partial_i\Theta+\mu\partial_i\Theta+\mu\partial_j\partial_j u_i,\\ \rho\ddot{\mathbf u}&=(\lambda+\mu)\nabla\Theta+\mu\nabla^2\mathbf u+\mathbf b.\end{aligned}\tag{1d}
$$

第二行仅适用于层内。跨界面使用式 (1b) 的积分形式。令穿过界面的薄柱高度趋于零，无面力时两端牵引抵消。焊接固体界面还要求位移相同，震源面的例外见第 6 节。

### 1B  波型分解与格林函数

令 $\mathbf c=\nabla\times\mathbf u$。对均匀层内的式 (1d) 分别取散度和旋度。利用 $\nabla\times\nabla\Theta=0$，纵向压缩和剪切旋转服从两个波速不同的方程。

$$
\begin{aligned}\rho\ddot\Theta&=(\lambda+2\mu)\nabla^2\Theta+\nabla\cdot\mathbf b,& v_P^2&=(\lambda+2\mu)/\rho,\\ \rho\ddot{\mathbf c}&=\mu\nabla^2\mathbf c+\nabla\times\mathbf b,& v_S^2&=\mu/\rho.\end{aligned}\tag{1e}
$$

#### 单位脉冲与点源

把惯性项减去应力散度记为线性算子 $\mathcal L$。定义因果格林张量 $G_{ij}$，第 $j$ 列是沿 $j$ 方向的单位脉冲体力在 $i$ 方向产生的位移。它满足同一表面条件、界面条件和下半空间辐射条件。

$$
\mathcal L_{i\ell}G_{\ell j}(x,x_s,t)=\delta_{ij}\delta_3(x-x_s)\delta(t),\qquad G_{ij}=0\ \ (t<0).\tag{1f}
$$

逐个叠加时间和空间上的单位脉冲。对式 (19) 所用的矩张量体力，分布导数对源坐标分部积分一次，正负号相消。星号表示时间卷积。

$$
\begin{aligned}u_i(x,t)&=\int d^3x'\int G_{ij}(x,x',t-t')b_j(x',t')\,dt',\\ &=G_{ij}(x,x_s,\cdot)*F_j+\partial_{x_{s,k}}G_{ij}(x,x_s,\cdot)*M_{jk}.\end{aligned}\tag{1g}
$$

#### 水平波数表示

水平分层使响应只依赖水平相对坐标。采用 $e^{i\Omega t}$ 逆变换，时间微分变为 $i\Omega$。水平逆变换中 $L=(\cos\varphi,\sin\varphi)$，极坐标雅可比给出式 (1) 的 $k$。

$$
\hat u_i(\mathbf r,z,\Omega)=\frac{1}{(2\pi)^2}\int_0^\infty k\,dk\int_0^{2\pi}\tilde u_i(k,\varphi,z,\Omega)e^{ikL\cdot\mathbf r}\,d\varphi.\tag{1h}
$$

每个 $(\Omega,k)$ 仅剩深度微分。第 3 节引入复模量和频移，第 6A 节完成方位积分，第 11 节恢复时间序列。

### 2  模型、展平与接收节点

采用北、东、下右手坐标系。深度向下为正，方位角从北顺时针量取。$r$ 沿震中到接收点的射线向外，$\theta$ 为方位角增大方向。输入深度、速度和密度分别用 km、km/s 和 g/cm³，Fortran 内部转为 m、m/s 和 kg/m³。公式中角度用弧度。

#### 地球展平

取 $R=6371$ km，物理深度 $d$ 处半径 $b=R-d$。由 $dz=R\,dd/b$ 积分得到计算深度。以 $n_\rho=1$ 为密度指数，逐行转换模型，然后再细分层。

$$
z=R\ln(R/b),\qquad v'=vR/b,\qquad \rho'=\rho(b/R)^{n_\rho}.\tag{2}
$$

地表弧长 $D=R\Delta$ 在接收半径处对应 $r_j=b_j\Delta$。Python 开启展平时将每个距离组的两端乘以 $b_j/R$，以六位小数写入 km。Fortran 直接使用传入的 km 值。若输入单位为度，Fortran 自行乘 $b_j\pi/180$。不要重复缩放。关闭展平时，Python 使用原距离。

展平后，源项使用恢复到物理半径的源层参数。积分后的频谱还乘以下因子，$b_s,b_j$ 分别为震源和接收半径。注意程序此处使用 $\delta=r_j/R$。

$$
C_j=\sqrt{(R/b_j)^{3-n_\rho}(R/b_s)^{5-n_\rho}\,\delta/\sin\delta},\qquad \lim_{\delta\to0}\delta/\sin\delta=1.\tag{3}
$$

#### 从离散模型到计算节点

重复深度表示界面上下两侧的值。对厚度 $H$ 的渐变层，定义 $e_v=2|v_2-v_1|/(v_1+v_2)$。速度有变化时，按半波长及允许相对变化计算子层数。

$$
N_v=\min\!\left(1+\left\lfloor\frac{4Hf_N}{v_1+v_2}\right\rfloor,1+\left\lfloor\frac{e_v}{\epsilon_v}\right\rfloor\right),\quad N=\max(N_P,N_S,1+\lfloor e_\rho/\epsilon_\rho\rfloor).\tag{4}
$$

$f_N$ 为奈奎斯特频率。恒速项取 1，流体上端不按 S 波变化细分。分辨率输入为百分数，非正值替换为 0.1%。在子层中点插值速度、密度和品质因子。最后一行定义半空间。`qslayer.f` 对层顶、源深和本批接收深度排序去重，并保存接收点的节点索引。

(qseis-propagation)=
## 分层传播与源面匹配

### 3  从波动方程到六维状态

采用逆变换 $u(t)=\int\hat u(f)e^{i2\pi ft}\,df$。设输出时窗长 $T$、抑制因子 $0<\eta<1$，则 $f_i=\ln\eta/(2\pi T)<0$，$\Omega=2\pi(f+i f_i)$。`qsqmodel.f` 采用常数品质因子，$Q\le0$ 时对应括号取 1。流体的 S 波因子也取 1。

$$
\tilde v_P=v_P(1+i/2Q_P),\quad \tilde v_S=v_S(1+i/2Q_S),\quad \xi=\rho\tilde v_P^2,\quad \mu=\rho\tilde v_S^2,\quad \lambda=\xi-2\mu.\tag{5}
$$

在各向同性均匀子层内，令 $a=\rho\Omega^2$，应力以拉伸为正。无体力区的频域动量平衡及本构关系为

$$
\partial_j\sigma_{ij}+a u_i=0,\quad \varepsilon_{ij}=\tfrac12(\partial_i u_j+\partial_j u_i),\quad \sigma_{ij}=\lambda\delta_{ij}\nabla\!\cdot u+2\mu\varepsilon_{ij}.\tag{6}
$$

#### 水平谱分解

对水平波数 $k>0$，取单位方向 $L$ 和正交方向 $T_h=e_z\times L$。提出平面波因子 $\exp(ikL\cdot x_h)$，写 $u_z=U,\ u_L=iV,\ u_{T_h}=iW$。撇号表示深度导数。$\partial_L=ik$ 给出如下谱系数，转换到圆柱谐波时再处理角相位。

$$
\begin{aligned}\nabla\!\cdot u&=U'-kV,& Z&=\sigma_{zz}=\xi U'-\lambda kV,\\ X&=\sigma_{zL}/i=\mu(V'+kU),& S&=\sigma_{zT_h}/i=\mu W'.\end{aligned}\tag{7}
$$

竖直平衡给出 $Z'=kX-aU$。再由 $\sigma_{LL}=\lambda U'-\xi kV$ 得 $X'=-k\sigma_{LL}-aV$。消去 $U'$ 后，P–SV 及 SH 分别满足

$$
\frac{d}{dz}\begin{bmatrix}U\\Z\\V\\X\end{bmatrix}=\begin{bmatrix}0&1/\xi&\lambda k/\xi&0\\-a&0&0&k\\-k&0&0&1/\mu\\0&-\lambda k/\xi&(\xi-\lambda^2/\xi)k^2-a&0\end{bmatrix}\begin{bmatrix}U\\Z\\V\\X\end{bmatrix}.\tag{8}
$$

$$
\frac{d}{dz}\begin{bmatrix}W\\S\end{bmatrix}=\begin{bmatrix}0&1/\mu\\\mu k^2-a&0\end{bmatrix}\begin{bmatrix}W\\S\end{bmatrix}.\tag{9}
$$

因此数组 `y(1:6)` 依次存放 $(U,Z,V,X,W,S)$。焊接固体界面处位移和牵引连续，界面两侧可直接传递同一状态，但应变与水平应力可以跳变。

### 3A  由平衡方程消元求模态

令 $D=d/dz$。式 (1h) 中每个平面波满足 $\partial_L=ik$ 和 $\partial_{T_h}=0$。采用第 3 节的相位约定，梯度沿列求导。

$$
\nabla\mathbf u=\begin{bmatrix}-kV&0&iDV\\-kW&0&iDW\\ikU&0&DU\end{bmatrix}_{(L,T_h,z)},\quad \sigma_{LL}=\lambda DU-\xi kV,\quad\sigma_{T_hL}=-\mu kW.\tag{9a}
$$

取矩阵对称部分代入式 (6) 即得式 (7)。将竖直、纵向和横向动量方程逐项展开，水平两式各除以 $i$。

$$
\begin{aligned}DZ+ik(iX)+aU&=0,& DU&=(Z+\lambda kV)/\xi,\\ DX+k\sigma_{LL}+aV&=0,& DV&=X/\mu-kU,\\ DS+k\sigma_{T_hL}+aW&=0,& DW&=S/\mu.\end{aligned}\tag{9b}
$$

将右列代回左列，得到式 (8)–(9) 的牵引导数。反过来，消去牵引得到两个耦合的二阶方程和一个独立的 SH 方程。

$$
\begin{aligned}(\xi D^2+a-\mu k^2)U-(\lambda+\mu)kDV&=0,\\(\lambda+\mu)kDU+(\mu D^2+a-\xi k^2)V&=0,\\(\mu D^2+a-\mu k^2)W&=0.\end{aligned}\tag{9c}
$$

#### 从特征方程构造基底

令 $D$ 作用在 $e^{s\zeta}$ 上。前两式的系数矩阵须有非零零空间。将对角元乘积与非对角元乘积相减，利用 $\xi-\mu=\lambda+\mu$ 合并同次幂。

$$
\begin{aligned}0&=(\xi s^2+a-\mu k^2)(\mu s^2+a-\xi k^2)+(\lambda+\mu)^2k^2s^2\\&=[\xi(s^2-k^2)+a][\mu(s^2-k^2)+a].\end{aligned}\tag{9d}
$$

取第一因子的根 $s=\pm p$，无旋条件 $DV=kU$ 可用 $(U,V)=(s,k)$ 满足。取第二因子的根 $s=\pm q$，无散条件 $DU=kV$ 给出 $(U,V)=(k,s)$。由式 (7) 恢复牵引，分别为 $(A,Bs)$ 和 $(Bs,A)$，即式 (11)。SH 取 $(W,S)=(1,\mu s)$。

### 4  模态基与近静态稳定化

将 $e^{s\zeta}$ 代入上一节状态方程，$\zeta$ 为层内局部深度。P–SV 的特征多项式为 $(s^2-p^2)(s^2-q^2)$，SH 为 $s^2-q^2$。按 `qswaveno.f` 取复平方根的主值，使实部非负。

$$
p=\sqrt{k^2-a/\xi},\qquad q=\sqrt{k^2-a/\mu},\qquad A=2\mu k^2-a,\qquad B=2\mu k.\tag{10}
$$

由位移和牵引关系代回，得到两组列向量。$\sigma=+1$ 的支向上衰减或辐射，$-1$ 的支向下衰减或辐射。

$$
P_\sigma=(\sigma p,A,k,\sigma Bp)^{\mathsf T},\qquad D_\sigma=(k,\sigma Bq,\sigma q,A)^{\mathsf T}.\tag{11}
$$

$$
E=[P_+,P_-,D_+,D_-],\quad y_P(\zeta)=E\,\operatorname{diag}(e^{p\zeta},e^{-p\zeta},e^{q\zeta},e^{-q\zeta})\,c.\tag{12}
$$

`qsve2am.f` 将状态转为局部振幅。分别取 P、SV 两支的和与差即可求得逆变换，适用于动态分支。

$$
\begin{aligned}u&=(-AU+kX)/(2ap),& v&=(-Z+BV)/(2a),\\ w&=(-kZ+AV)/(2aq),& x&=(BU-X)/(2a),\\ c&=(u+v,-u+v,-w+x,w+x)^{\mathsf T}.&&\end{aligned}\tag{13}
$$

#### 两个根接近时

当 $a\to0$，$p,q\to k$，同号的列趋于线性相关。令 $\chi=(p-q)\zeta$，$H_0=\xi k^2/a$。`qsmatrix0.f` 保留前两列并取下面两个差商，仍分别乘 $e^{q\zeta},e^{-q\zeta}$。这样得到同一解空间的基 $E_0(\zeta)$。

$$
D_+^0=H_0(D_+-P_+ e^\chi),\qquad D_-^0=H_0(D_-+P_- e^{-\chi}).\tag{14}
$$

利用平方差与指数级数，避免直接相减。

$$
\begin{aligned}H_0(k-p)&=\frac{k^2}{k+p},\quad H_0(k-q)=\frac{\xi k^2}{\mu(k+q)},\\ H_0(1-e^{\pm\chi})&=\mp\frac{(\lambda+\mu)k^2\zeta}{\mu(p+q)}\sum_{n=0}^{\infty}\frac{(\pm\chi)^n}{(n+1)!}.\end{aligned}\tag{15}
$$

自由表面模式 0、两支 SV 均保留且 $|p-q|\le0.1k$、$|p-q|h\le0.1$ 时才用此基，$h$ 是层厚。级数末项阈值为 $10^{-12}$。程序在入口求解 $E_0(0)c=y_P$，在出口使用 $E_0(\pm h)$。即使 $f=0$，虚频移仍然存在。

### 5  边界条件与稳定推进

记第 $\ell$ 个节点的 P–SV 基底为 $H_\ell\in\mathbb C^{4\times2}$，SH 基底为 $t_\ell\in\mathbb C^2$。默认空气密度为零。自由表面满足 $Z=X=S=0$，故可选 $H_1=[e_1,e_3]$、$t_1=(1,0)^{\mathsf T}$。底部只保留向下辐射解，$H_L=[P_-,D_-]$、$t_L=(1,-\mu q)^{\mathsf T}$。去除自由表面时，顶部用 $[P_+,D_+]$ 和 $(1,\mu q)^{\mathsf T}$。

#### 归一化消去增长因子

$d=+1$ 从上往下走向源，$d=-1$ 从下往上走向源。令 $I_+=(1,3)$、$I_-=(2,4)$，$I_d$ 指沿推进方向会增长的行。令 $E_*$ 表示本层选用的 $E$ 或 $E_0$。入口处定义

$$
C=E_*(0)^{-1}H_\ell,\quad O=(C_{I_d,:})^{-1},\quad M=CO,\quad D=\operatorname{diag}(e^{-ph},e^{-qh}).\tag{16}
$$

于是 $M_{I_d,:}=I_2$。将基底右乘 $T_\ell=OD$ 后再推进，增长行变为 $D^{-1}I_2 D=I_2$，另一对行从左右各乘一个衰减因子。程序直接构造出口振幅，从不形成 $D^{-1}$。

$$
M'_{I_d,:}=I_2,\qquad M'_{I_{-d},:}=D M_{I_{-d},:}D,\qquad H_{\ell+d}=E_*(dh)M'.\tag{17}
$$

这相当于将物理传播算子作用于 $H_\ell T_\ell$。`orth` 是所选子块的逆，`step` 保存 $T_\ell$。这里的归一化令子块为单位阵，一般不满足欧氏正交条件。

#### SH 的标量归一化

由 $W''=q^2W$ 得到双曲函数传播矩阵。将其乘 $g=e^{-qh}$，用 $g\cosh(qh)=(1+g^2)/2$ 消去大指数。`qshksh.f` 实际推进为

$$
t_{\ell+d}=\begin{bmatrix}c&s/(\mu q)\\\mu q s&c\end{bmatrix}t_\ell,\qquad c=(1+g^2)/2,\qquad s=d(1-g^2)/2.\tag{18}
$$

保存 $g_\ell=g$ 用于接收点恢复。对于每个 $(f,k)$，上下两支分别推进到同一源面，介质发生变化时用下一层参数重新分解状态。

(qseis-sources)=

### 6  点源跳量与六个基本源

在北东下坐标中，体力密度写为 $f_i=F_i\delta_3-M_{ij}\partial_j\delta_3$。用 $[g]=g(z_s^-)-g(z_s^+)$ 表示上侧减下侧。源面参数 $\xi_s=\rho_s v_{P,s}^2$、$\mu_s=\rho_s v_{S,s}^2$ 和 $\lambda_s=\xi_s-2\mu_s$ 按 `qssource.f` 使用实数。

#### 从分布项求跳量

分段光滑函数的导数含 $-[g]\delta(z-z_s)$。将其代入应力散度并匹配 $\delta'$ 的系数，得到 $[u_z]=-M_{zz}/\xi_s$ 和 $[u_h]=-M_{hz}/\mu_s$。再匹配 $\delta$ 项。法向平衡中 $M_{zL}$ 与剪切牵引的奇异项抵消，水平平衡保留法向位移跳量的泊松耦合。

$$
\begin{aligned}{}[U]&=-M_{zz}/\xi_s,&[Z]&=F_z,\\{}[V]&=iM_{Lz}/\mu_s,&[X]&=-iF_L-k(M_{LL}-\lambda_s M_{zz}/\xi_s),\\{}[W]&=iM_{T_hz}/\mu_s,&[S]&=-iF_{T_h}-k M_{T_h L}.\end{aligned}\tag{19}
$$

上式为第 3 节的平面波基。方位积分将第 $m$ 阶谐波乘以 $i^m J_m(kr)$，圆柱 SH 基使用 $\nabla_h(\cdot)\times e_z/k$，故最后两行还需反号。二维逆变换给出公因子 $1/(2\pi)$。例如 $M_{NE}=1$ 使 $M_{LL}=\sin2\theta_k$、$M_{T_hL}=\cos2\theta_k$，乘 $i^2$ 后得到第 4、6 行的 $k,-k$。

#### 源矩阵

列顺序为 `ex ss ds cl fz fh`。它们对应单位各向同性矩、$M_{NE}=1$、$M_{ND}=1$、对角阵 $(-1/2,-1/2,1)$、向下力和向北力。设 $b=\mu_s/\xi_s$，对称非对角项同时取值。

$$
2\pi F(k)=\begin{bmatrix}-1/\xi_s&0&0&-1/\xi_s&0&0\\0&0&0&0&1&0\\0&0&-1/\mu_s&0&0&0\\-2kb&k&0&k(3-4b)/2&0&1\\0&0&-1/\mu_s&0&0&0\\0&-k&0&0&0&1\end{bmatrix}.\tag{20}
$$

代码计算 `F = sfct0 + k * sfct1`。六列的角阶数 $m=(0,2,1,0,0,1)$，角符号 $c=(1,-1,1,1,1,1)$。积分时不能再乘一次 $1/(2\pi)$。

### 6A  震源不连续项与方位积分

令 $\delta_s=\delta(z-z_s)$，源水平坐标取零。设 $J_i=[u_i]$ 为上减下的位移跳量。对分段光滑场，深度导数的奇异部分为 $-J_i\delta_s$。对称矩张量体力的水平变换和应力奇异系数 $C_{ij}$ 分别为

$$
\begin{aligned}\tilde b_i&=(F_i-ikM_{iL})\delta_s-M_{iz}\delta_s',\\ \sigma_{ij}&=\sigma_{ij}^{\rm reg}+C_{ij}\delta_s,\\ C_{ij}&=-\lambda_s J_z\delta_{ij}-\mu_s(J_i\delta_{jz}+J_j\delta_{iz}).\end{aligned}\tag{20a}
$$

将式 (20a) 代入含体力的频域动量平衡。惯性项无分布导数，规则应力的深度导数贡献 $-[\sigma_{iz}^{\rm reg}]\delta_s$。分别比较两类奇异项。

$$
\delta_s'\!:\ C_{iz}=M_{iz},\qquad \delta_s\!:\ [\sigma_{iz}^{\rm reg}]=F_i-ikM_{iL}+ik C_{iL}.\tag{20b}
$$

所以 $J_z=-M_{zz}/\xi_s$，$J_h=-M_{hz}/\mu_s$。代入 $C_{zL}=M_{Lz}$、$C_{LL}=\lambda_sM_{zz}/\xi_s$ 和 $C_{T_hL}=0$，再把水平分量除以 $i$，逐行得到式 (19)。

#### 从平面波到圆柱谐波

令 $H_m$ 为 $\cos(m\varphi)$ 或 $\sin(m\varphi)$。把相位展开成角向傅里叶级数，用正交性保留 $\pm m$ 两项，利用 $J_{-m}=(-1)^mJ_m$ 合并。零阶只取一次。

$$
\begin{aligned}e^{ix\cos\beta}&=\sum_{\ell=-\infty}^{\infty} i^\ell J_\ell(x)e^{i\ell\beta},\\ \frac1{2\pi}\int_0^{2\pi} H_m(\varphi)e^{ikr\cos(\varphi-\theta)}\,d\varphi&=i^mJ_m(kr)H_m(\theta).\end{aligned}\tag{20c}
$$

以 $M_{ND}=1$ 为例，$(M_{Lz},M_{T_hz})=(\cos\varphi,-\sin\varphi)$。对式 (19) 的第 3、5 行乘 $i^1$，再对 SH 行变号以符合第 10 节基底。两行系数均为 $-1/\mu_s$。最后由式 (1h) 留下 $1/(2\pi)$，得到式 (20) 的第三列。

(qseis-depths)=

### 7  一次源面匹配与反向恢复

上下边界分别给出源面节点 $s$ 的基底 $H_s^U,H_s^L$ 和 $t_s^U,t_s^L$。设两侧待定系数为 $B_U,B_L\in\mathbb C^{2\times6}$ 以及 $b_U,b_L\in\mathbb C^{1\times6}$。把上下极限的差设为第 6 节的跳量，同时求解六个右端。

$$
\begin{aligned}{}[H_s^U\ \ -H_s^L]\begin{bmatrix} B_U\\B_L\end{bmatrix}&=F_{1:4,:},\\{}[t_s^U\ \ -t_s^L]\begin{bmatrix} b_U\\b_L\end{bmatrix}&=F_{5:6,:}.\end{aligned}\tag{21}
$$

负号只来自上减下的跳量定义。恢复下侧场时用正的 $B_L,b_L$。P–SV 和 SH 分别进行一次四阶和二阶求解。无需 SH 时可省略后者。

#### 为什么可以逆序累乘

记物理层传播为 $\mathcal P_\ell$。由 $H_{\ell+d}=\mathcal P_\ell H_\ell T_\ell$，如果下一节点的系数为 $x_{\ell+d}$，当前节点所需的系数就是 $T_\ell x_{\ell+d}$。所以无需反演物理传播矩阵。从源向两侧分别递推，$d$ 仍指向源。

$$
\Pi_s=I_2,\quad \gamma_s=1,\qquad \Pi_\ell=T_\ell\Pi_{\ell+d},\quad \gamma_\ell=g_\ell\gamma_{\ell+d}.\tag{22}
$$

$$
Y_{\ell,1:4}=H_\ell\Pi_\ell B_\alpha,\qquad Y_{\ell,5:6}=t_\ell\gamma_\ell b_\alpha,\qquad \alpha=\begin{cases}U&\ell\le s,\\ L&\ell>s.\end{cases}\tag{23}
$$

`qsmulti.f` 在接收点预存 `pbase` $=H_\ell T_\ell$ 和 `tbase` $=t_\ell g_\ell$。因此再乘的是相邻节点的 $\Pi_{\ell+d}$ 和 $\gamma_{\ell+d}$。与源相邻时第一步已经包含。等深时直接用上侧基底。

#### 手算索引例子

若源在节点 4，接收点在 1、3、4、6，省略右端系数后，四个 P–SV 基底依次为

$$
H_1T_1T_2T_3,\qquad H_3T_3,\qquad H_4^U,\qquad H_6T_6T_5.\tag{24}
$$

深度 1 和 3 共用 $T_3$。同一节点的输出按输入顺序提取。交换矩阵次序、重复乘第一步或对下侧再取负号，都会产生错误波形。

#### 从共享系数到各深度的应力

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

(qseis-integration)=
## 波数积分与物理量恢复

### 8  时间窗截断与公共波数网格

第 $j$ 个深度、第 $i$ 道的起始时刻为 $t_{0,ji}=t_{\rm start}+r_{ji}/v_{\rm red}$，无归算时去掉第二项。`qscut` 逐深度估算哪些深层的 P 波能落入时窗。这是选择计算模型的数值规则，与 Python 另存的 P、S 走时表用途不同。

#### 射线筛选

水平慢度 $p_h=\sin i/v$ 沿射线不变。层厚 $h_l$、速度 $v_l$、垂直慢度 $u_l=\sqrt{v_l^{-2}-p_h^2}$。由 $h_l\tan i$ 和 $h_l/(v_l\cos i)$ 分别得水平投影和走时。

$$
x(p_h)=\sum_l n_l h_l p_h/u_l,\qquad t(p_h)=\sum_l n_l h_l/(v_l^2 u_l).\tag{25}
$$

源与接收点之间 $n_l=1$，两者下方到候选反射界面之间 $n_l=2$，其余为零。程序以 $2n_r+10$ 个慢度步长采样并按距离线性插值。等深直达波另用 $r/v_P$。遇到底部高速层时，以临界慢度 $p_c=1/v_{\rm fast}$ 加入首波候选。

$$
t_{\rm head}(r)=t(p_c)+p_c[r-x(p_c)],\qquad r\ge x(p_c).\tag{26}
$$

保留满足 $\min_i(t_i-t_{0,ji})<T$ 的最深候选。令截断后层数为 $N_j$，保留剖面的累计厚度为 $H_j$，波数采样率为 $s_k$。程序先确定每个深度的长度尺度。

$$
L_j=\max\{\max(1,s_k)r_{j,\max},3H_j\},\qquad \Delta k_j=\pi/L_j,\qquad k_n=n\Delta k_j,\quad n\ge1.\tag{27}
$$

#### 模式决定共享范围

普通 km 输入下，`MULTI` 取 $N_*=\max_jN_j,\ L_*=\max_j L_j$，故 $\Delta k_*=\min_j\Delta k_j$。`GROUPED` 要求层数相等且长度差不超过首个长度的 $10^{-12}$ 倍。距离数组可以不同。角度输入保留各自网格。

即使公共网格更细，截断与积分节点也已改变，不能保证新旧结果逐值相等。Python 缩小批次会重新选择公共网格。Fortran 的频谱内存分批发生在公共网格确定之后。

### 9  积分上限、平滑与差分

令 $h_j=|z_j-z_s|$，$d_{ji}^2=h_j^2+r_{ji}^2$。对每个距离、深度和频率，震源半径系数 $a_0$ 决定高斯空间滤波。$v_{P,s}$ 取计算模型的源层值，$\Delta f$ 见第 11 节。

$$
a_d=a_0\min\{d_{ji},v_{P,s}/(f+\Delta f)\},\qquad G(k)=\exp[-(ka_d)^2/2].\tag{28}
$$

#### 自动搜索和显式慢度窗

未给出有效慢度窗时，`estimate_limits` 用最小距离和前四个矩源的位移谱构造指标。每一深度独立维护峰值，从首个网格点向高波数搜索。

$$
A_j(k)=kG(k)\left(\sum_{b=1}^4\sum_{l\in\{1,3,5\}}|Y_{lb}(z_j;k)|^2\right)^{1/2}.\tag{29}
$$

当指标降至当前峰值的 `eps_estimate_wavenumber` 倍或为零时停止。首轮用半径 $a_0d_{j1}$，次轮从首轮终点起，用 $f_N$ 限制半径。两轮探测都沿用零频率的复介质参数。搜索上限分别为 10000 和 45000 个波数索引。得到端点 $K_0,K_N$ 后插值。

$$
\begin{aligned}\mathbf c(f)&=\mathbf c_0+(\mathbf c_N-\mathbf c_0)\sqrt{f^2+(\pi f_i)^2}/f_N,\\ \mathbf c_b&=(0,0,0.8K_b,K_b),\qquad b\in\{0,N\}.\end{aligned}\tag{30}
$$

显式四角慢度窗用 $\mathbf c_0=0,\ \mathbf c_N=2\pi f_N\mathbf p$，将 s/km 换成 s/m，并跳过直流项。在 $[c_2,c_3]$ 内权重为 1，在两侧过渡带用 $\cos(\pi x/2)$，$x$ 从平顶边缘到外缘由 0 增至 1，窗外权重为 0。

令 $p_d$ 为差分阶数。设 $N_k=2+\lfloor c_{N,4}^{\max}/\Delta k\rfloor+p_d$，上标表示全批最大值。对每个深度，$c_{N,4}$ 为该深度的高频外角点。

$$
\begin{aligned}u&=\min(2+\lfloor c_4(f)/\Delta k\rfloor,N_k-p_d,2+\lfloor c_{N,4}/\Delta k\rfloor),\\l&=\min(1+\lfloor c_1(f)/\Delta k\rfloor,u)+p_d,\qquad l\le n\le u.\end{aligned}\tag{31}
$$

#### 差分变换的来源

由贝塞尔方程，$\mathcal D_\nu J_\nu(kr)=d_{ji}^2J_\nu(kr)$。该算子在权重 $k\,dk$ 下分部积分后自伴，端点项可忽略时得到

$$
\begin{aligned}\mathcal D_\nu&=h_j^2+\nu^2/k^2-k^{-1}\partial_k-\partial_k^2,\\ \int aJ_\nu k\,dk&=d_{ji}^{-2p_d}\int(\mathcal D_\nu^{p_d}a)J_\nu k\,dk.\end{aligned}\tag{32}
$$

程序对已平滑的谱用中心差分代替两项导数，每次各耗一侧一个网格点，最后再加窗。$p_d=$ `ndtrans`，默认 0。有限区间和差分会引入误差，须用不同采样率复核。

(qseis-stress)=

### 10  从谱状态恢复 19 个分量

角符号 $c=1$ 时令 $(F,G)=(\cos m\theta,\sin m\theta)$，$c=-1$ 时交换。于是 $\partial_\theta F=-cmG$、$\partial_\theta G=cmF$。将水平场分解为 $V\nabla_h(J_m F)/k+W\nabla_h(J_m G)\times e_z/k$。用下列恒等式将径向导数和角向导数化为相邻阶。

$$
2J_m'(x)=J_{m-1}(x)-J_{m+1}(x),\qquad 2mJ_m(x)/x=J_{m-1}(x)+J_{m+1}(x).\tag{33}
$$

`qswvint.f` 在接收点采用实数 $\mu_r=\rho v_S^2$、$\lambda_r=\rho v_P^2-2\mu_r$ 和 $\xi_r=\lambda_r+2\mu_r$。由 $Z=\xi_r U'-\lambda_r kV$ 消去 $U'$，得到体应变核。定义九个核与阶数。

$$
\begin{aligned}a_{1:5}&=(U,(V+cW)/2,(V-cW)/2,(Z-2\mu_r kV)/\xi_r,Z),\\a_{6:9}&=((X+cS)/2,(X-cS)/2,kV,kW),\\ \nu&=(m,m-1,m+1,m,m,m-1,m+1,m,m).\end{aligned}\tag{34}
$$

记第 9 节的高斯为 $G_k$、余弦窗为 $w_k$。下式均为单个波数的贡献，最后对 $k$ 求和。取 $x=kr$，$d^2=h_j^2+r^2$。

$$
\begin{aligned}y_l&=k\Delta k\,w_k\,\mathcal D_{\nu_l}^{p_d}(a_l G_k),\qquad B_l=y_l J_{\nu_l}(x)/d^{2p_d},\\ (B_{10},B_{11})&=y_1(J_{m-1},J_{m+1})/d^{2p_d}.\end{aligned}\tag{35}
$$

由应变定义 $\varepsilon_{\theta\theta}=(u_r+\partial_\theta u_\theta)/r$、$\varepsilon_{r\theta}=\omega_z+(\partial_\theta u_r-u_\theta)/r$ 及 $\boldsymbol\omega=\nabla\times u/2$，对 $r>0$ 得到

$$
\begin{aligned}A_r&=[(m-1)B_2+(m+1)B_3]/r,\\ C_r&=c[(m-1)B_2-(m+1)B_3]/r,\\ (u_z,u_r,u_\theta,\Theta)&=(B_1,B_2-B_3,-c(B_2+B_3),B_4),\\ (\sigma_{zz},\sigma_{zr},\sigma_{z\theta})&=(B_5,B_6-B_7,-c(B_6+B_7)),\\ (\varepsilon_{zz},\varepsilon_{zr},\varepsilon_{z\theta})&=(B_5-\lambda_r B_4,\sigma_{zr},\sigma_{z\theta})/(2\mu_r),\\ (\varepsilon_{\theta\theta},\varepsilon_{rr},\varepsilon_{r\theta})&=(-A_r,-B_8+A_r,B_9/2-C_r),\\ \sigma_{ab}&=\lambda_r\Theta\delta_{ab}+2\mu_r\varepsilon_{ab},\qquad a,b\in\{r,\theta\},\\ \omega_z&=B_9/2,\\ \omega_r&=-ck(B_{10}+B_{11})/2-\varepsilon_{z\theta},\\ \omega_\theta&=-k(B_{10}-B_{11})/2+\varepsilon_{zr}.\end{aligned}\tag{36}
$$

$\Theta=\operatorname{tr}\varepsilon$。剪应变为张量分量。轴上分支见[第 10B 节](#qseis-axis)。

### 10A  从柱坐标位移到应变和旋转

先讨论单个波数、$r>0$ 和零阶差分。记 $J=J_m(x)$，$x=kr$，点号在本节只表示对 $x$ 求导。径向与方位分量的角因子分别为第 10 节的 $F$ 和 $G$。对两个水平势取梯度并作叉乘。

$$
\begin{aligned}u_r&=(V\dot J+cmWJ/x)F,& u_\theta&=(-cmVJ/x-W\dot J)G,\\ u_z&=UJF,& \Theta&=(U'-kV)JF.\end{aligned}\tag{36a}
$$

用式 (33) 展开，令 $b_\pm=(V\pm cW)J_{m\mp1}/2$，则 $u_r=(b_+-b_-)F$，$u_\theta=-c(b_++b_-)G$。同样将 $V,W$ 换成 $X,S$ 即得两个剪切牵引分量。

#### 极坐标基底也随方位变化

由 $\partial_\theta e_r=e_\theta$ 和 $\partial_\theta e_\theta=-e_r$ 可知，沿方位的方向导数含有基矢导数。计算对角分量和径向剪切的几何项。

$$
\begin{aligned}\frac{u_r+\partial_\theta u_\theta}{r}&=-\frac{(m-1)b_++(m+1)b_-}{r}F,\\ \frac{\partial_\theta u_r-u_\theta}{r}&=-c\frac{(m-1)b_+-(m+1)b_-}{r}G.\end{aligned}\tag{36b}
$$

第一项等于 $\varepsilon_{\theta\theta}$。水平散度为 $-kVJF$，故减去该项得到 $\varepsilon_{rr}$。将梯度分成对称与反对称两部分可得

$$
\begin{aligned}2\omega_z&=\partial_r u_\theta-(\partial_\theta u_r-u_\theta)/r=kWJG,\\ \varepsilon_{r\theta}&=\omega_z+(\partial_\theta u_r-u_\theta)/r,\\ \omega_r&=r^{-1}\partial_\theta u_z-\varepsilon_{z\theta},\qquad \omega_\theta=\varepsilon_{zr}-\partial_r u_z.\end{aligned}\tag{36c}
$$

首行最后一步使用贝塞尔方程。式 (33) 将 $u_z$ 的两个水平导数化成相邻阶。再按式 (34)–(35) 对各核加权，提取 $F,G$ 的系数，即为式 (36)。实现中高阶差分按核分别进行。轴线上需改用[第 10B 节](#qseis-axis)给出的极限。

(qseis-axis)=

### 10B  轴线极限、界面与流体

$r=0$ 时实际接收点不能与震源重合。以下采用计算模型中的深度，启用展平时取展平后的深度。$z_j$ 通常为接收深度。若指定独立接收端模型，$z_j$ 取主模型中匹配面（接收端模型底界）的深度。对于单道零震中距记录，`qscut` 用从 $z_s$ 到 $z_j$ 各层的垂向走时求直达 P 波到时 $T_P=\sum_\ell h_\ell/v_{P,\ell}$。设 $d=|z_j-z_s|$。若匹配面与震源等深（$d=0$），只能取 $p_d=0$。

当 $p_d=0$ 时，几何因子 $g_0=1$。当 $p_d>0$ 且 $d>0$ 时，$g_0=d^{-2p_d}$。利用 $J_0(0)=1$、$J_{-1}(x)=-J_1(x)\sim-x/2$ 和 $J_2(x)\sim x^2/8$ 对式 (36) 取极限。用式 (35) 的 $y_l$ 定义 $D_0=k(y_2+y_3)/2$ 和 $D_2=ky_2/2$，则 `qswvint.f` 给出的水平分量为

$$
\begin{aligned}(\varepsilon_{\theta\theta},\varepsilon_{rr},\varepsilon_{r\theta})&=g_0\begin{cases}(-D_0,-y_8+D_0,0)&m=0,\\(0,0,0)&m=1,\\(-D_2,D_2,-cD_2)&m=2,\end{cases}\\(\sigma_{\theta\theta},\sigma_{rr},\sigma_{r\theta})&=\lambda_r B_4(1,1,0)+2\mu_r(\varepsilon_{\theta\theta},\varepsilon_{rr},\varepsilon_{r\theta}).\end{aligned}\tag{47}
$$

当 $m=0$ 时，$y_2=y_3$ 且 $y_9=0$，故水平剪切分量为零。轴线上 $B_4=\Theta=g_0 y_4 J_m(0)$，当 $m=1,2$ 时该项为零。每项只乘一次 $g_0$。可在相同差分阶数下用邻近正距离检验轴上连续性。检验积分精度时，可加密波数网格并与 $p_d=0$ 的结果对比。源面取上侧解，精确落在材料界面的节点材料索引按下层判断。研究界面应力时分别计算界面上下邻近点。

当输入 $v_S\le0.05v_P$ 时，程序将其替换为 $0.045v_P$ 并设置流体掩码。传播时采用动态基，对反向 SV 行和相应耦合项投影，接收基也作投影。SH 步进仍存在。应核对海洋接收点的运动输出掩码及近似的适用性。

若旧版求解器在 $p_d>0$ 时漏乘 $g_0$，应在使用水平应变或应力之前重算含零震中距的距离组。体应变项已经含有这一因子，不能用同一倍数缩放整个应力张量。

### 11  从复频谱到时间序列

Python 用请求间隔 $\Delta t_{\rm req}$ 计算 $n_t=\operatorname{round}(T/\Delta t_{\rm req}+1)$。Fortran 包含首尾采样点，按下面的实际时间间隔输出。内部 FFT 补至 2 的整数次幂。

$$
\Delta t=T/(n_t-1),\quad N=2^{\lceil\log_2 n_t\rceil}=2n_f,\quad\Delta f=1/(N\Delta t),\quad f_N=n_f\Delta f.\tag{37}
$$

#### 震源时间函数

内置脉冲 $w(t)=2\sin^2(\pi t/\tau)/\tau$，支撑区间为 $[0,\tau]$，面积为 1。`wavelet_duration` 给出 $\tau/\Delta t$，非正值取 2。利用 $2\sin^2x=1-\cos2x$ 逐项积分，令 $x=f\tau$，可得

$$
W(f)=\int_0^\tau w(t)e^{-i2\pi ft}dt=\frac{i(e^{-i2\pi x}-1)}{2\pi x(1-x^2)},\quad W(0)=1,\quad W(1/\tau)=-1/2.\tag{38}
$$

在 $|x-1|\le10^{-4}$ 附近，程序用 $-1/[x(1+x)]$。类型 0 为自定义矩率，需在时长与类型行之后写点数 $n_w$ 和样值，$2\le n_w\le1024$。相邻点间隔 $h=\tau/(n_w-1)$。程序精确积分分段线性插值，零频取梯形面积，不自动归一。

$$
W_0(f)=\sum_{n=0}^{n_w-2}e^{-i2\pi fnh}\int_0^h\left[w_n+(w_{n+1}-w_n)t/h\right]e^{-i2\pi ft}\,dt.\tag{39}
$$

#### 时间归算与反变换

令 $s=i\Omega$，$K_l$ 为积分及展平修正后的频谱。仪器项 $H(s)=A\prod(s-z_a)/\prod(s-p_b)$，默认 $H=1$。实现仅在 $|A|\ne1$ 时乘增益。对 $f_l=l\Delta f$ 先移相再施加仪器与源谱。

$$
\begin{aligned}C_l&=K_l e^{s_l t_{0,ji}}H(s_l)W(f_l),\qquad 0\le l<n_f,\\ x_n&=\Delta f\,e^{-2\pi f_i n\Delta t}\operatorname{Re}\sum_{l=0}^{N-1}C_l e^{i2\pi ln/N}.\end{aligned}\tag{40}
$$

补齐 $C_{N-l}=\overline{C_l}$（$1\le l<n_f$），设 $C_{n_f}=0$。只写前 $n_t$ 点。类型 0、1 输出速率，类型 2 在 Fortran 中输出 $\Delta t\sum_{u=0}^n x_u$。ASCII 首列是 $t_{\rm start}+n\Delta t$，物理时刻还要加各道的 $r/v_{\rm red}$。

程序内部用双精度求解。文本输出时，时间、波形和分层模型表转为 float32，按 ES17.8E3 保留九位有效数字。按空白分列并读成 float32 可恢复原值。若时间起点很大，相邻时刻可能舍入到同一个数，此时按输入起点、采样间隔和样点编号重建时间轴。

(qseis-rotation)=

### 12  震源合成、坐标和分量顺序

用下标 $N,E,D$ 表示北、东、下。Fortran 模式 1 的矩张量顺序是 `NN EE DD NE ED ND`。Python 的六元 `focal_mechanism` 依次为 `NN NE ND EE ED DD`。两者单位都是 N·m。把相同的六个数直接从一个接口复制到另一个接口，会改变震源。

Fortran 模式 2 令走向单位向量为 $a$、下倾向量为 $b$，滑动角为 $\psi$。取 $u=a\cos\psi-b\sin\psi$、$n=a\times b$，则旋转矩阵 $R_s$ 和源张量满足

$$
\begin{aligned}R_s&=[(u-n)/\sqrt 2,\ a\sin\psi+b\cos\psi,\ (u+n)/\sqrt 2],\\M&=R_s\,\operatorname{diag}(I-C/2+D,I-C/2,I+C-D)\,R_s^{\mathsf T}.\end{aligned}\tag{41}
$$

$I,C,D$ 是输入的各向同性矩、CLVD 矩和双力偶矩。走向 $\phi$ 与倾角 $\delta$ 给出 $a=(\cos\phi,\sin\phi,0)$ 和 $b=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta)$。

#### 方位角权重

令 $\alpha$ 为震源指向接收点的方位角，$I=\operatorname{tr}M/3,\ D_2=(M_{NN}-M_{EE})/2$。由 $e_r=(\cos\alpha,\sin\alpha,0)$ 和 $e_\theta=(-\sin\alpha,\cos\alpha,0)$ 投影出 $M_{rr},M_{r\theta},M_{rD},M_{\theta D}$。代入第 6 节的源基，得到两组权重。

$$
\begin{aligned}w_{\rm ex}&=I,\qquad w_{\rm cl}=M_{DD}-I,\\ w_{\rm ss}&=M_{NE}\sin2\alpha+D_2\cos2\alpha,\\ w_{\rm ds}&=M_{ND}\cos\alpha+M_{ED}\sin\alpha,\\ w_{\rm ss}^{T}&=M_{NE}\cos2\alpha-D_2\sin2\alpha,\\ w_{\rm ds}^{T}&=M_{ND}\sin\alpha-M_{ED}\cos\alpha.\end{aligned}\tag{42}
$$

对 `tt ezt ert szt srt oz or`，用 $w_{\rm ss}^T G_{\rm ss}+w_{\rm ds}^T G_{\rm ds}$，其余分量用四个普通权重与对应格林函数的点积。Fortran 单力模式 3 对前一组用 $G_{\rm fh}(F_N\sin\alpha-F_E\cos\alpha)$，其余用 $G_{\rm fz}F_D+G_{\rm fh}(F_N\cos\alpha+F_E\sin\alpha)$。Python 读库接口只合成矩源。

#### 旋转至东、北、上

以原生 $(r,\theta,z)$ 为列，向量和对称张量分别变换为

$$
Q=\begin{bmatrix}\sin\alpha&\cos\alpha&0\\\cos\alpha&-\sin\alpha&0\\0&0&-1\end{bmatrix},\quad v_{\rm ENU}=Qv,\quad A_{\rm ENU}=QAQ^{\mathsf T}.\tag{43}
$$

`rotate=True` 返回向量 `E N U` 或张量 `EE EN EU NN NU UU`。`rotate=False` 的位移与旋转为 $(v_r,-v_\theta,-v_z)$。张量则为 $(A_{\theta\theta},A_{r\theta},-A_{z\theta},A_{rr},-A_{zr},A_{zz})$。例如方位角为零时，径向指北，原生横向指东，向下位移变为向上分量的负值。

(qseis-finite)=
## 面源与破裂时延

### 13  源窗与断层几何

水平面源表示同一深度、同时激发且机制相同的点源分布。倾斜断层破裂需要逐单元计算震源深度、距离、方位和激发时刻。两种操作也可以组合，此时每个单元都要再施加一次水平空间平滑。

#### 水平傅里叶变换

设水平分布 $P(\boldsymbol\xi)$ 的面积分为 1。水平平移不变性使固定笛卡尔坐标下任一物理量 $u$ 成为点源响应 $G$ 与 $P$ 的卷积。对水平傅里叶积分作代换 $\mathbf y=\mathbf x-\boldsymbol\xi$，得到

$$
u(\mathbf x)=\int_{\mathbb R^2} G(\mathbf x-\boldsymbol\xi)P(\boldsymbol\xi)\,d^2\xi,\qquad
\widehat u(\mathbf k)=\widehat G(\mathbf k)
\int_{\mathbb R^2}e^{-i\mathbf k\cdot\boldsymbol\xi}P(\boldsymbol\xi)\,d^2\xi .
$$

令 $k=|\mathbf k|$、$r=|\boldsymbol\xi|$。对于径向对称分布，$\exp(-ikr\cos\theta)$ 的方位积分为 $2\pi J_0(kr)$，各方位阶数因此共用同一标量乘子。

$$
H(k)=2\pi\int_0^\infty P(r)J_0(kr)\,r\,dr,\qquad H(0)=1 .
$$

点源对应 $H=1$。均匀圆盘半径为 $a$，令 $x=kr$，利用 $(xJ_1(x))'=xJ_0(x)$ 得

$$
P_D(r)=\frac{\mathbf{1}_{r\le a}}{\pi a^2},\qquad
H_D(k)=\frac{2}{(ka)^2}\int_0^{ka}xJ_0(x)\,dx
=\frac{2J_1(ka)}{ka}
=1-\frac{(ka)^2}{8}+\frac{(ka)^4}{192}+O((ka)^6).
$$

高斯分布在两个水平方向上的标准差均为 $\sigma$，密度可分离为两个归一化一维密度的乘积。分别对指数配方后积分得

$$
P_G(r)=\frac{e^{-r^2/(2\sigma^2)}}{2\pi\sigma^2},\qquad
H_G(k)=\prod_{j=1}^2 e^{-\sigma^2 k_j^2/2}=e^{-\sigma^2 k^2/2}.
$$

这种归一化保持总矩或总力不变。`qswvint.f` 在波数差分前将核乘以保留符号的谱窗。自动截断对高斯源采用固定宽度，对圆盘采用未加窗的谱，避免将 $J_1$ 的内部零点误判成尾部衰减。

#### 倾斜矩形子断层

在北东下坐标中，走向 $\phi$ 自北顺时针量取，倾角 $\delta$ 朝走向右侧向下量取，滑动角 $\lambda_r$ 向上倾方向为正。沿走向、下倾、法向和滑动方向的单位向量为

$$
\begin{aligned}
\mathbf t&=(\cos\phi,\sin\phi,0),\\
\mathbf d&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf d\times\mathbf t,\qquad
\mathbf b=\cos\lambda_r\,\mathbf t-\sin\lambda_r\,\mathbf d .
\end{aligned}
$$

断层两侧相对切向滑动 $D\mathbf b$ 产生矩密度 $C_{ijkl}D b_k n_l$。将各向同性刚度张量代入并缩并，因 $\mathbf b\cdot\mathbf n=0$，体积项消失。对长 $L$、宽 $W$ 且标量矩密度均匀的子断层，

$$
M_0=\int_A \mu D\,dA,\qquad
\mathcal M_{ij}=\frac{M_0}{LW}(b_i n_j+n_i b_j).
$$

上式采用 SI 单位，程序直接读取每行总标量矩 $M_0$。若均匀滑动跨越剪切模量不同的介质层，应先分块，再分别给定各块地震矩。记顶边起点为 $\mathbf x_0$，$K_{ij}$ 为单位矩到公共坐标系下所求物理量的响应，公共震源谱为 $S(s)$。单个子断层的精确贡献为

$$
\begin{aligned}
\mathbf x(a,b)&=\mathbf x_0+a\mathbf t+b\mathbf d,\qquad s=2\pi(-f_i+i f),\\
U(s)&=S(s)\int_0^L\!\int_0^W
 K_{ij}(\mathbf x_R,\mathbf x(a,b),s)\mathcal M_{ij}\,
 e^{-s\tau(a,b)}\,db\,da .
\end{aligned}
$$

在带衰减的傅里叶积分中令 $t'=t-\tau$ 得到延时因子。当 $V_r>0$ 时，破裂从面内 $(a_h,b_h)$ 沿径向扩展。若 $V_r=0$，取 $\tau=t_0$。沿走向取 $N_x$ 个单元、下倾取 $N_y$ 个单元，以中点求积，得到

$$
\begin{aligned}
a_p&=(p-\tfrac12)L/N_x,\quad b_q=(q-\tfrac12)W/N_y,\\
\tau_{pq}&=t_0+\sqrt{(a_p-a_h)^2+(b_q-b_h)^2}/V_r\quad(V_r>0),\\
M^{pq}_{ij}&=\frac{M_0}{N_xN_y}(b_i n_j+n_i b_j),\\
U(s)&\simeq S(s)\sum_{p=1}^{N_x}\sum_{q=1}^{N_y}
K_{ij}(\mathbf x_R,\mathbf x(a_p,b_q),s)M^{pq}_{ij}e^{-s\tau_{pq}}.
\end{aligned}
$$

被积函数二阶连续可微时，中点求积对两方向网格间距均具二阶精度。起裂点、介质界面和近断层接收点附近需分别加密两方向直至目标量稳定。时窗应覆盖末次破裂及其波到达。

各单元到接收点的距离、方位 $\alpha$ 不同。接收点位置为 $(r_0\cos\alpha_0,r_0\sin\alpha_0,z_R)$。减去单元坐标得到水平偏移，以双参数反正切求得 $\alpha$。取 $\beta=\alpha-\alpha_0$，按 $(z,r,t)$ 顺序变换

$$
Q=\begin{pmatrix}1&0&0\\0&\cos\beta&-\sin\beta\\0&\sin\beta&\cos\beta\end{pmatrix},\qquad
\mathbf v_0=Q\mathbf v,\quad T_0=QTQ^{\mathsf{T}}.
$$

运动与旋转按向量变换，应力和应变按二阶张量变换，体积应变保持不变。水平偏移为零时采用参考方位。`qsfault.f` 逐单元重建传播模型与积分网格，采用第 12 节矩张量加权，旋转后累加复频谱。最后对每个选中分量、每个接收深度调用一次 `qsfftinv`，统一施加公共子波和仪器响应。

(qseis-code)=
## 公式、程序与参考文献

### 建模与传播

以下按执行顺序标出子程序、输入输出和公式。主程序和子程序都在独立仓库的 `SourceCode` 目录，包内对应 `fortran_src_codes/qseis2027_src`。除特殊说明外，子程序名加 `.f` 即为文件名。

#### 建立同一组接收点的积分网格

`qsmain.f` 调用 `qsgetinp`，由 `getdata` 跳过注释。`qsglobal.h` 声明共享网格、层参数和选项。式 (37) 确定 `dt, nf, df`。震源记录按式 (41) 转为北、东、下矩张量，随后选定输出分量。

`qsgetinp` 按式 (2) 展平，`qssublay` 按式 (4) 细分。`qslayer` 把层顶、震源和接收深度排序去重。`nno` 将节点映射到介质层，`ls` 和 `izrec` 标出源和接收点。`qscut` 与 `qsfilters` 均位于 `qsgetinp.f`。前者按式 (25)–(27) 确定模型截断和网格跨度，后者设置通行波型。

`qsmain.f` 对照 `nbase` 和 `gridlen` 分批，`idx` 保存原请求顺序。`qssource` 已按式 (19)–(20) 生成六个基源的 `sfct0` 和 `sfct1`。式 (1a)–(1h) 与 (6)–(9) 是以下解析层解的出发点，程序在谱域逐层计算。

#### 每个频率和波数上的边值问题

`qswvint` 调用 `qsqmodel`，按式 (5) 得到 `cla, cmu, acc`，即 $\lambda,\mu,a$。其内部例程 `kernel` 分流。只有一个深度时 `qskern` 调用 `qspsv` 与所需的 `qssh`。多个深度共用 `qsmulti`。两条路径均由 `qswaveno` 按式 (9d)–(10) 计算 `kp, ks, wa, wb`。

`qsve2am` 和 `qsam2ve` 按式 (11)–(13) 在状态与模态之间变换。近静态时 `qsmatrix0` 按式 (14)–(15) 消除相近根相减的精度损失。`qsmulti` 按式 (16)–(17) 形成 `orth` 与 `step`。`qshksh` 按式 (18) 形成缩放的 SH 传播矩阵。

`cdgemp` 同时解式 (21) 的六个右端。`qsmulti` 逆向累乘 `step, decay`，配合 `pbase, tbase` 按式 (22)–(24) 恢复每个深度的六维状态。输出依次索引状态、基源和批内深度。

### 积分与输出

#### 从六行状态到波形

`qswvint.f` 中的 `estimate_limits` 按式 (28)–(31) 搜索各深度的波数范围。`cache_bessel` 用 `qsbsj` 缓存 $J_{-1}$ 至 $J_3$。超过缓存范围时现场计算。波场按 512 个波数分块，两边保留差分所需的重叠点。

内部例程 `integrate` 先将式 (34) 的九个核写入 `y0`。逐距离施加高斯因子，按式 (32) 差分，再乘 `taper` 和 $k\Delta k$。`yb` 对应式 (35) 的 $B_l$，`g` 按式 (36) 累积 19 个分量。`accum` 保留每个深度的结果，只把 `ich` 标记的源与分量写入 `bank`。式 (3) 在空间积分后生效。

`qsfftinv` 读取 `bank` 中一个频率乘距离的切片。`qswavelet` 计算式 (38)–(39) 的子波谱，`four1` 执行式 (40) 的正号指数和。`qsfftinv` 补回阻尼，必要时对速率积分。`qsputtime` 写时间列，保留原始点数。

额外震源由 `qsmultis` 按式 (42) 逐分量加权。已有波形模式把相邻两个实数暂存为复数的实部和虚部，奇数长度末点只写实部。该路径直接处理时域文件。各工作区大小见式 (45)。

#### 从目录追踪到应力分量

`create_qseis2027_bulk.py` 组织作业，`create_qseis2027.py` 选择可执行文件。`read_qseis2027.py` 完成读取与合成，按式 {ref}`(44) <qseis-storage>` 定位二进制记录，按式 (43) 旋转对称张量的两个指标。

例如竖向正应力。式 (7) 定义 $Z$，式 (23) 在各接收点恢复状态第 2 行。式 (34)–(35) 将其变为 $B_5$。`integrate` 逐波数加到第 11 槽 `szz`。对各矩源逆变换并读取后，按式 (42) 的普通权重叠加。翻转竖轴两次，得到 ENU 中的 $\sigma_{UU}=\sigma_{zz}$。

### 从公式定位实现

**模型与时间窗。** `qsgetinp.f` 读取参数并执行 `qscut` 和 `qsfilters`。`qssublay.f` 细分渐变层，`qslayer.f` 插入节点。`qsmain.f` 负责批量、输出索引和频谱装配。

**传播。** `qsqmodel.f`、`qswaveno.f` 形成复模量和垂直波数。`qsve2am.f`、`qsam2ve.f`、`qsmatrix0.f` 和 `qshksh.f` 实现换基和推进。`qssource.f` 产生跳量。多深度入口 `qsmulti.f` 与单深度入口 `qskern.f` 分别调用相应算法。

**积分与合成。** `qswvint.f`、`qsbsj.f`、`taper.f` 执行空间积分，`qsmultis.f` 组合震源，`qswavelet.f` 和 `qsfftinv.f` 恢复时间序列。`create_qseis2027_bulk.py` 与 `create_qseis2027.py` 建库。`read_qseis2027.py`、`_qseis.py` 和 `geo.py` 负责读取、时间轴和旋转。

### 方法出处与版本范围

稳定传播方法背景见 Wang, R. (1999). A simple orthonormalization method for stable and efficient computation of Green’s functions. Bulletin of the Seismological Society of America, 89(3), 733–741. [DOI 10.1785/BSSA0890030733](https://doi.org/10.1785/BSSA0890030733)。

Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534. 另见[参考文献](references.md)。
