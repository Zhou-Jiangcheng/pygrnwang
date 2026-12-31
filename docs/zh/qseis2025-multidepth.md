# QSEIS2025 多接收深度格林函数计算手册

**不推荐**使用 QSEIS2025 开展新计算。新建分层半空间库请使用 [QSEIS2027](qseis2027.md)。本页保留旧版流程，供复现已有计算。

## 1  计算目标与模式选择

同一震源下，接收点从地表移至断层深处，传播所经过的材料和界面也随之改变。只把地表结果的深度标签改掉，无法得到地下应力。QSEIS2025 在每个频率与水平波数上求解满足上下边界条件的位移与牵引，再在各接收点恢复状态。

设震源深度为 $z_s$，第 $j$ 个接收深度为 $z_j$，第 $i$ 道的计算距离为 $r_{ji}$。对第 $b$ 个单位源，物理量 $a$ 的格林函数可分解为

$$
G_{ab}(r_{ji},z_j,t)=\mathcal F^{-1}\!\left[W(f)\int_0^\infty \mathcal H_{a,j}(k,r_{ji})\,Y_b(z_j;k,f)\,k\,dk\right].\tag{1}
$$

$Y_b$ 是六维谱状态，$\mathcal H$ 包含贝塞尔函数、空间平滑及从状态到物理量的变换，$W$ 为源谱。时间归算、仪器响应及数值修正在后文展开。共享部分是边界基底的推进和源面匹配。接收深度、距离、材料、积分以及逆变换仍进入各自的结果。

### 怎样选模式

**multi** 是新建库的默认值。固定震源深度和距离组，使用各接收点所需的最深模型和最细波数间隔。在同一批次中，一次计算可同时得到源上方、源下方和与源等深的结果。比较不同批次前先检验数值收敛性。

**grouped** 保留各深度原有的截断和网格，只在它们相容时共享传播。适合复核已有单深度库。若网格都不同，一次启动中仍可能有多个独立求解。

**single** 按原单深度输入逐个运行。各深度需要不同波形或模型时用此模式。缺少模式字段的旧库仍按此模式调度。

### 阅读路径

第 2–12 节从层状模型推导到时域分量。第 13–16 节给出独立 Fortran 和 Python 操作、读库和内存预算。第 17–18 节提供核验算例和排错步骤。所有公式均对应随附源码的实现，特别标明理想连续关系与程序离散约定的差别。

**先做一次应力计算。** 使用第 13 节的独立示例或第 15 节的 Python 脚本。第 12 节说明如何将槽位与物理方向对应。若目标是和旧库逐文件比对，先选 `grouped`，随后再测 `multi` 的速度与差异。

## 2  模型、展平与接收节点

采用北、东、下右手坐标系。深度向下为正，方位角从北顺时针量取。$r$ 沿震中到接收点的射线向外，$\theta$ 为方位角增大方向。输入深度、速度和密度分别用 km、km/s 和 g/cm³，Fortran 内部转为 m、m/s 和 kg/m³。公式中角度用弧度。

### 地球展平

取 $R=6371$ km，物理深度 $d$ 处半径 $b=R-d$。由 $dz=R\,dd/b$ 积分得到计算深度。以 $n_\rho=1$ 为密度指数，逐行转换模型，然后再细分层。

$$
z=R\ln(R/b),\qquad v'=vR/b,\qquad \rho'=\rho(b/R)^{n_\rho}.\tag{2}
$$

地表弧长 $D=R\Delta$ 在接收半径处对应 $r_j=b_j\Delta$。Python 开启展平时将每个距离组的两端乘以 $b_j/R$，以六位小数写入 km。Fortran 直接使用传入的 km 值。若输入单位为度，Fortran 自行乘 $b_j\pi/180$。不要重复缩放。关闭展平时，Python 使用原距离。

展平后，源项使用恢复到物理半径的源层参数。积分后的频谱还乘以下因子，$b_s,b_j$ 分别为震源和接收半径。注意程序此处使用 $\delta=r_j/R$。

$$
C_j=\sqrt{(R/b_j)^{3-n_\rho}(R/b_s)^{5-n_\rho}\,\delta/\sin\delta},\qquad \lim_{\delta\to0}\delta/\sin\delta=1.\tag{3}
$$

### 从离散模型到计算节点

重复深度表示界面上下两侧的值。对厚度 $H$ 的渐变层，定义 $e_v=2|v_2-v_1|/(v_1+v_2)$。速度有变化时，按半波长及允许相对变化计算子层数。

$$
N_v=\min\!\left(1+\left\lfloor\frac{4Hf_N}{v_1+v_2}\right\rfloor,1+\left\lfloor\frac{e_v}{\epsilon_v}\right\rfloor\right),\quad N=\max(N_P,N_S,1+\lfloor e_\rho/\epsilon_\rho\rfloor).\tag{4}
$$

$f_N$ 为奈奎斯特频率。恒速项取 1，流体上端不按 S 波变化细分。分辨率输入为百分数，非正值替换为 0.1%。在子层中点插值速度、密度和品质因子。最后一行定义半空间。`qslayer.f` 对层顶、源深和本批接收深度排序去重，并保存接收点的节点索引。

## 3  从波动方程到六维状态

采用逆变换 $u(t)=\int\hat u(f)e^{i2\pi ft}\,df$。设输出时窗长 $T$、抑制因子 $0<\eta<1$，则 $f_i=\ln\eta/(2\pi T)<0$，$\Omega=2\pi(f+i f_i)$。`qsqmodel.f` 采用常数品质因子，$Q\le0$ 时对应括号取 1。流体的 S 波因子也取 1。

$$
\tilde v_P=v_P(1+i/2Q_P),\quad \tilde v_S=v_S(1+i/2Q_S),\quad \xi=\rho\tilde v_P^2,\quad \mu=\rho\tilde v_S^2,\quad \lambda=\xi-2\mu.\tag{5}
$$

在各向同性均匀子层内，令 $a=\rho\Omega^2$，应力以拉伸为正。无体力区的频域动量平衡及本构关系为

$$
\partial_j\sigma_{ij}+a u_i=0,\quad \varepsilon_{ij}=\tfrac12(\partial_i u_j+\partial_j u_i),\quad \sigma_{ij}=\lambda\delta_{ij}\nabla\!\cdot u+2\mu\varepsilon_{ij}.\tag{6}
$$

### 水平谱分解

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

## 4  模态基与近静态稳定化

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

### 两个根接近时

当 $a\to0$，$p,q\to k$，同号的列趋于线性相关。令 $\chi=(p-q)\zeta$，$H_0=\xi k^2/a$。`qsmatrix0.f` 保留前两列并取下面两个差商，仍分别乘 $e^{q\zeta},e^{-q\zeta}$。这样得到同一解空间的基 $E_0(\zeta)$。

$$
D_+^0=H_0(D_+-P_+ e^\chi),\qquad D_-^0=H_0(D_-+P_- e^{-\chi}).\tag{14}
$$

利用平方差与指数级数，避免直接相减。

$$
\begin{aligned}H_0(k-p)&=\frac{k^2}{k+p},\quad H_0(k-q)=\frac{\xi k^2}{\mu(k+q)},\\ H_0(1-e^{\pm\chi})&=\mp\frac{(\lambda+\mu)k^2\zeta}{\mu(p+q)}\sum_{n=0}^{\infty}\frac{(\pm\chi)^n}{(n+1)!}.\end{aligned}\tag{15}
$$

自由表面模式 0、两支 SV 均保留且 $|p-q|\le0.1k$、$|p-q|h\le0.1$ 时才用此基，$h$ 是层厚。级数末项阈值为 $10^{-12}$。程序在入口求解 $E_0(0)c=y_P$，在出口使用 $E_0(\pm h)$。即使 $f=0$，虚频移仍然存在。

## 5  边界条件与稳定推进

记第 $\ell$ 个节点的 P–SV 基底为 $H_\ell\in\mathbb C^{4\times2}$，SH 基底为 $t_\ell\in\mathbb C^2$。默认空气密度为零。自由表面满足 $Z=X=S=0$，故可选 $H_1=[e_1,e_3]$、$t_1=(1,0)^{\mathsf T}$。底部只保留向下辐射解，$H_L=[P_-,D_-]$、$t_L=(1,-\mu q)^{\mathsf T}$。去除自由表面时，顶部用 $[P_+,D_+]$ 和 $(1,\mu q)^{\mathsf T}$。

### 归一化消去增长因子

$d=+1$ 从上往下走向源，$d=-1$ 从下往上走向源。令 $I_+=(1,3)$、$I_-=(2,4)$，$I_d$ 指沿推进方向会增长的行。令 $E_*$ 表示本层选用的 $E$ 或 $E_0$。入口处定义

$$
C=E_*(0)^{-1}H_\ell,\quad O=(C_{I_d,:})^{-1},\quad M=CO,\quad D=\operatorname{diag}(e^{-ph},e^{-qh}).\tag{16}
$$

于是 $M_{I_d,:}=I_2$。将基底右乘 $T_\ell=OD$ 后再推进，增长行变为 $D^{-1}I_2 D=I_2$，另一对行从左右各乘一个衰减因子。程序直接构造出口振幅，从不形成 $D^{-1}$。

$$
M'_{I_d,:}=I_2,\qquad M'_{I_{-d},:}=D M_{I_{-d},:}D,\qquad H_{\ell+d}=E_*(dh)M'.\tag{17}
$$

这相当于将物理传播算子作用于 $H_\ell T_\ell$。`orth` 是所选子块的逆，`step` 保存 $T_\ell$。这里的归一化令子块为单位阵，一般不满足欧氏正交条件。

### SH 的标量归一化

由 $W''=q^2W$ 得到双曲函数传播矩阵。将其乘 $g=e^{-qh}$，用 $g\cosh(qh)=(1+g^2)/2$ 消去大指数。`qshksh.f` 实际推进为

$$
t_{\ell+d}=\begin{bmatrix}c&s/(\mu q)\\\mu q s&c\end{bmatrix}t_\ell,\qquad c=(1+g^2)/2,\qquad s=d(1-g^2)/2.\tag{18}
$$

保存 $g_\ell=g$ 用于接收点恢复。对于每个 $(f,k)$，上下两支分别推进到同一源面，介质发生变化时用下一层参数重新分解状态。

## 6  点源跳量与六个基本源

在北东下坐标中，体力密度写为 $f_i=F_i\delta_3-M_{ij}\partial_j\delta_3$。用 $[g]=g(z_s^-)-g(z_s^+)$ 表示上侧减下侧。源面参数 $\xi_s=\rho_s v_{P,s}^2$、$\mu_s=\rho_s v_{S,s}^2$ 和 $\lambda_s=\xi_s-2\mu_s$ 按 `qssource.f` 使用实数。

### 从分布项求跳量

分段光滑函数的导数含 $-[g]\delta(z-z_s)$。将其代入应力散度并匹配 $\delta'$ 的系数，得到 $[u_z]=-M_{zz}/\xi_s$ 和 $[u_h]=-M_{hz}/\mu_s$。再匹配 $\delta$ 项。法向平衡中 $M_{zL}$ 与剪切牵引的奇异项抵消，水平平衡保留法向位移跳量的泊松耦合。

$$
\begin{aligned}{}[U]&=-M_{zz}/\xi_s,&[Z]&=F_z,\\{}[V]&=iM_{Lz}/\mu_s,&[X]&=-iF_L-k(M_{LL}-\lambda_s M_{zz}/\xi_s),\\{}[W]&=iM_{T_hz}/\mu_s,&[S]&=-iF_{T_h}-k M_{T_h L}.\end{aligned}\tag{19}
$$

上式为第 3 节的平面波基。方位积分将第 $m$ 阶谐波乘以 $i^m J_m(kr)$，圆柱 SH 基使用 $\nabla_h(\cdot)\times e_z/k$，故最后两行还需反号。二维逆变换给出公因子 $1/(2\pi)$。例如 $M_{NE}=1$ 使 $M_{LL}=\sin2\theta_k$、$M_{T_hL}=\cos2\theta_k$，乘 $i^2$ 后得到第 4、6 行的 $k,-k$。

### 源矩阵

列顺序为 `ex ss ds cl fz fh`。它们对应单位各向同性矩、$M_{NE}=1$、$M_{ND}=1$、对角阵 $(-1/2,-1/2,1)$、向下力和向北力。设 $b=\mu_s/\xi_s$，对称非对角项同时取值。

$$
2\pi F(k)=\begin{bmatrix}-1/\xi_s&0&0&-1/\xi_s&0&0\\0&0&0&0&1&0\\0&0&-1/\mu_s&0&0&0\\-2kb&k&0&k(3-4b)/2&0&1\\0&0&-1/\mu_s&0&0&0\\0&-k&0&0&0&1\end{bmatrix}.\tag{20}
$$

代码计算 `F = sfct0 + k * sfct1`。六列的角阶数 $m=(0,2,1,0,0,1)$，角符号 $c=(1,-1,1,1,1,1)$。积分时不能再乘一次 $1/(2\pi)$。

## 7  一次源面匹配与反向恢复

上下边界分别给出源面节点 $s$ 的基底 $H_s^U,H_s^L$ 和 $t_s^U,t_s^L$。设两侧待定系数为 $B_U,B_L\in\mathbb C^{2\times6}$ 以及 $b_U,b_L\in\mathbb C^{1\times6}$。把上下极限的差设为第 6 节的跳量，同时求解六个右端。

$$
\begin{aligned}{}[H_s^U\ \ -H_s^L]\begin{bmatrix} B_U\\B_L\end{bmatrix}&=F_{1:4,:},\\{}[t_s^U\ \ -t_s^L]\begin{bmatrix} b_U\\b_L\end{bmatrix}&=F_{5:6,:}.\end{aligned}\tag{21}
$$

负号只来自上减下的跳量定义。恢复下侧场时用正的 $B_L,b_L$。P–SV 和 SH 分别进行一次四阶和二阶求解。无需 SH 时可省略后者。

### 为什么可以逆序累乘

记物理层传播为 $\mathcal P_\ell$。由 $H_{\ell+d}=\mathcal P_\ell H_\ell T_\ell$，如果下一节点的系数为 $x_{\ell+d}$，当前节点所需的系数就是 $T_\ell x_{\ell+d}$。所以无需反演物理传播矩阵。从源向两侧分别递推，$d$ 仍指向源。

$$
\Pi_s=I_2,\quad \gamma_s=1,\qquad \Pi_\ell=T_\ell\Pi_{\ell+d},\quad \gamma_\ell=g_\ell\gamma_{\ell+d}.\tag{22}
$$

$$
Y_{\ell,1:4}=H_\ell\Pi_\ell B_\alpha,\qquad Y_{\ell,5:6}=t_\ell\gamma_\ell b_\alpha,\qquad \alpha=\begin{cases}U&\ell\le s,\\ L&\ell>s.\end{cases}\tag{23}
$$

`qsmulti.f` 在接收点预存 `pbase` $=H_\ell T_\ell$ 和 `tbase` $=t_\ell g_\ell$。因此再乘的是相邻节点的 $\Pi_{\ell+d}$ 和 $\gamma_{\ell+d}$。与源相邻时第一步已经包含。等深时直接用上侧基底。

### 手算索引例子

若源在节点 4，接收点在 1、3、4、6，省略右端系数后，四个 P–SV 基底依次为

$$
H_1T_1T_2T_3,\qquad H_3T_3,\qquad H_4^U,\qquad H_6T_6T_5.\tag{24}
$$

深度 1 和 3 共用 $T_3$。同一节点的输出按输入顺序提取。交换矩阵次序、重复乘第一步或对下侧再取负号，都会产生错误波形。

## 8  时间窗截断与公共波数网格

第 $j$ 个深度、第 $i$ 道的起始时刻为 $t_{0,ji}=t_{\rm start}+r_{ji}/v_{\rm red}$，无归算时去掉第二项。`qscut` 逐深度估算哪些深层的 P 波能落入时窗。这是选择计算模型的数值规则，与 Python 另存的 P、S 走时表用途不同。

### 射线筛选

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

### 模式决定共享范围

普通 km 输入下，`MULTI` 取 $N_*=\max_jN_j,\ L_*=\max_j L_j$，故 $\Delta k_*=\min_j\Delta k_j$。`GROUPED` 要求层数相等且长度差不超过首个长度的 $10^{-12}$ 倍。距离数组可以不同。角度输入保留各自网格。

即使公共网格更细，截断与积分节点也已改变，不能保证新旧结果逐值相等。Python 缩小批次会重新选择公共网格。Fortran 的频谱内存分批发生在公共网格确定之后。

## 9  积分上限、平滑与差分

令 $h_j=|z_j-z_s|$，$d_{ji}^2=h_j^2+r_{ji}^2$。对每个距离、深度和频率，震源半径系数 $a_0$ 决定高斯空间滤波。$v_{P,s}$ 取计算模型的源层值，$\Delta f$ 见第 11 节。

$$
a_d=a_0\min\{d_{ji},v_{P,s}/(f+\Delta f)\},\qquad G(k)=\exp[-(ka_d)^2/2].\tag{28}
$$

### 自动搜索和显式慢度窗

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

### 差分变换的来源

由贝塞尔方程，$\mathcal D_\nu J_\nu(kr)=d_{ji}^2J_\nu(kr)$。该算子在权重 $k\,dk$ 下分部积分后自伴，端点项可忽略时得到

$$
\begin{aligned}\mathcal D_\nu&=h_j^2+\nu^2/k^2-k^{-1}\partial_k-\partial_k^2,\\ \int aJ_\nu k\,dk&=d_{ji}^{-2p_d}\int(\mathcal D_\nu^{p_d}a)J_\nu k\,dk.\end{aligned}\tag{32}
$$

程序对已平滑的谱用中心差分代替两项导数，每次各耗一侧一个网格点，最后再加窗。$p_d=$ `ndtrans`，默认 0。有限区间和差分会引入误差，须用不同采样率复核。

## 10  从谱状态恢复 19 个分量

角符号 $c=1$ 时令 $(F,G)=(\cos m\theta,\sin m\theta)$，$c=-1$ 时交换。于是 $\partial_\theta F=-cmG$、$\partial_\theta G=cmF$。将水平场分解为 $V\nabla_h(J_m F)/k+W\nabla_h(J_m G)\times e_z/k$。用下列恒等式将径向导数和角向导数化为相邻阶。

$$
2J_m'(x)=J_{m-1}(x)-J_{m+1}(x),\qquad 2mJ_m(x)/x=J_{m-1}(x)+J_{m+1}(x).\tag{33}
$$

`qswvint.f` 在接收点采用实数 $\mu_r=\rho v_S^2,\ \lambda_r=\rho v_P^2-2\mu_r,\ \xi_r=\lambda_r+2\mu_r$。由 $Z=\xi_r U'-\lambda_r kV$ 消去 $U'$，得到体应变核。定义九个核与阶数。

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

$\Theta=\operatorname{tr}\varepsilon$。剪应变为张量分量。轴上分支见第 18 节。

## 11  从复频谱到时间序列

Python 用请求间隔 $\Delta t_{\rm req}$ 计算 $n_t=\operatorname{round}(T/\Delta t_{\rm req}+1)$。Fortran 包含首尾采样点，按下面的实际时间间隔输出。内部 FFT 补至 2 的整数次幂。

$$
\Delta t=T/(n_t-1),\quad N=2^{\lceil\log_2 n_t\rceil}=2n_f,\quad\Delta f=1/(N\Delta t),\quad f_N=n_f\Delta f.\tag{37}
$$

### 震源时间函数

内置脉冲 $w(t)=2\sin^2(\pi t/\tau)/\tau$，支撑区间为 $[0,\tau]$，面积为 1。`wavelet_duration` 给出 $\tau/\Delta t$，非正值取 2。利用 $2\sin^2x=1-\cos2x$ 逐项积分，令 $x=f\tau$，可得

$$
W(f)=\int_0^\tau w(t)e^{-i2\pi ft}dt=\frac{i(e^{-i2\pi x}-1)}{2\pi x(1-x^2)},\quad W(0)=1,\quad W(1/\tau)=-1/2.\tag{38}
$$

在 $|x-1|\le10^{-4}$ 附近，程序用 $-1/[x(1+x)]$。类型 0 为自定义矩率，需在时长与类型行之后写点数 $n_w$ 和样值，$2\le n_w\le1024$。相邻点间隔 $h=\tau/(n_w-1)$。程序精确积分分段线性插值，零频取梯形面积，不自动归一。

$$
W_0(f)=\sum_{n=0}^{n_w-2}e^{-i2\pi fnh}\int_0^h\left[w_n+(w_{n+1}-w_n)t/h\right]e^{-i2\pi ft}\,dt.\tag{39}
$$

### 时间归算与反变换

令 $s=i\Omega$，$K_l$ 为积分及展平修正后的频谱。仪器项 $H(s)=A\prod(s-z_a)/\prod(s-p_b)$，默认 $H=1$。实现仅在 $|A|\ne1$ 时乘增益。对 $f_l=l\Delta f$ 先移相再施加仪器与源谱。

$$
\begin{aligned}C_l&=K_l e^{s_l t_{0,ji}}H(s_l)W(f_l),\qquad 0\le l<n_f,\\ x_n&=\Delta f\,e^{-2\pi f_i n\Delta t}\operatorname{Re}\sum_{l=0}^{N-1}C_l e^{i2\pi ln/N}.\end{aligned}\tag{40}
$$

补齐 $C_{N-l}=\overline{C_l}$（$1\le l<n_f$），设 $C_{n_f}=0$。只写前 $n_t$ 点。类型 0、1 输出速率，类型 2 在 Fortran 中输出 $\Delta t\sum_{u=0}^n x_u$。ASCII 首列是 $t_{\rm start}+n\Delta t$，物理时刻还要加各道的 $r/v_{\rm red}$。

## 12  震源合成、坐标和分量顺序

用下标 $N,E,D$ 表示北、东、下。Fortran 模式 1 的矩张量顺序是 `NN EE DD NE ED ND`。Python 的六元 `focal_mechanism` 依次为 `NN NE ND EE ED DD`。两者单位都是 N·m。把相同的六个数直接从一个接口复制到另一个接口，会改变震源。

Fortran 模式 2 令走向单位向量为 $a$、下倾向量为 $b$，滑动角为 $\psi$。取 $u=a\cos\psi-b\sin\psi$、$n=a\times b$，则旋转矩阵 $R_s$ 和源张量满足

$$
\begin{aligned}R_s&=[(u-n)/\sqrt 2,\ a\sin\psi+b\cos\psi,\ (u+n)/\sqrt 2],\\M&=R_s\,\operatorname{diag}(I-C/2+D,I-C/2,I+C-D)\,R_s^{\mathsf T}.\end{aligned}\tag{41}
$$

$I,C,D$ 是输入的各向同性矩、CLVD 矩和双力偶矩。走向 $\phi$ 与倾角 $\delta$ 给出 $a=(\cos\phi,\sin\phi,0)$ 和 $b=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta)$。

### 方位角权重

令 $\alpha$ 为震源指向接收点的方位角，$I=\operatorname{tr}M/3,\ D_2=(M_{NN}-M_{EE})/2$。由 $e_r=(\cos\alpha,\sin\alpha,0)$ 和 $e_\theta=(-\sin\alpha,\cos\alpha,0)$ 投影出 $M_{rr},M_{r\theta},M_{rD},M_{\theta D}$。代入第 6 节的源基，得到两组权重。

$$
\begin{aligned}w_{\rm ex}&=I,\qquad w_{\rm cl}=M_{DD}-I,\\ w_{\rm ss}&=M_{NE}\sin2\alpha+D_2\cos2\alpha,\\ w_{\rm ds}&=M_{ND}\cos\alpha+M_{ED}\sin\alpha,\\ w_{\rm ss}^{T}&=M_{NE}\cos2\alpha-D_2\sin2\alpha,\\ w_{\rm ds}^{T}&=M_{ND}\sin\alpha-M_{ED}\cos\alpha.\end{aligned}\tag{42}
$$

对 `tt ezt ert szt srt oz or`，用 $w_{\rm ss}^T G_{\rm ss}+w_{\rm ds}^T G_{\rm ds}$，其余分量用四个普通权重与对应格林函数的点积。Fortran 单力模式 3 对前一组用 $G_{\rm fh}(F_N\sin\alpha-F_E\cos\alpha)$，其余用 $G_{\rm fz}F_D+G_{\rm fh}(F_N\cos\alpha+F_E\sin\alpha)$。Python 读库接口只合成矩源。

### 旋转至东、北、上

以原生 $(r,\theta,z)$ 为列，向量和对称张量分别变换为

$$
Q=\begin{bmatrix}\sin\alpha&\cos\alpha&0\\\cos\alpha&-\sin\alpha&0\\0&0&-1\end{bmatrix},\quad v_{\rm ENU}=Qv,\quad A_{\rm ENU}=QAQ^{\mathsf T}.\tag{43}
$$

`rotate=True` 返回向量 `E N U` 或张量 `EE EN EU NN NU UU`。`rotate=False` 的位移与旋转为 $(v_r,-v_\theta,-v_z)$。张量则为 $(A_{\theta\theta},A_{r\theta},-A_{z\theta},A_{rr},-A_{zr},A_{zz})$。例如方位角为零时，径向指北，原生横向指东，向下位移变为向上分量的负值。

## 13  独立 Fortran 快速运行

以下命令从独立 QSEIS2025 仓库根目录开始。若使用 pygrnwang 源码包，源码和示例都位于 `fortran_src_codes/qseis2025_src`，将命令中的 `SourceCode` 与 `InputFile` 都替换为这个目录。运行无需 Python。

### 编译与启动

Linux 使用 gfortran 和 GNU Make。Windows 可直接运行已编译的程序，或先在带有 gfortran 和 GNU Make 的环境执行 `make -C SourceCode`。程序从标准输入读取输入文件路径，结果写入当前工作目录。请使用新的空目录，路径不要超过 160 个字符。

```bash
make -C SourceCode
mkdir run_depths && cd run_depths &&
  echo ../InputFile/qseis_multi.inp | ../SourceCode/qseis2025.bin
```

```powershell
# PowerShell
$src = (Resolve-Path .\SourceCode).Path
$inp = (Resolve-Path .\InputFile\qseis_multi.inp).Path
New-Item -ItemType Directory -Path .\run_depths -ErrorAction Stop
Set-Location -LiteralPath .\run_depths
$inp | & (Join-Path $src "qseis2025.exe")
```

### 接收深度和距离记录

示例 `qseis_multi.inp` 的第一条数据为震源深度 10 km。紧随其后的是下列五行。单深度输入用一行数值代替前两行即可，后面的距离格式保持不变。

```text
MULTI 6
0 3 7 13 20 24
0 1
3
10 45 80
```

`MULTI 6` 指定 6 个接收深度，可写 1 至 500 个。列表可跨行，列表中间不要插入注释。`0 1` 表示不等距、km，下一行的 3 是道数。等距用 `1 1` 并给首尾距离。第二个开关为 0 时单位为度。

以下替换段使用各自的积分网格。`2 1` 为多深度专用的等距 km 格式。共同道数之后每个深度一对起止值。单道需重复同一距离。

```text
GROUPED 2
0 7
2 1
3
15.000000 45.000000
14.983519 44.950557
```

原示例产生 558 个波形文件和 `layered_model.dat`。`ss_z0002.szz` 对应 3 km，`ss_z0005.szz` 对应 20 km。后缀按输入顺序编号，与内部求解顺序无关。

## 14  Fortran 参数与输出文件

接收距离之后按下列顺序填写。建议复制 `qseis_multi.inp` 再改值，保留示例中的零点、极点占位行。`getdata` 跳过以井号开头的注释行，直接按列表读取的数值行中不能插入注释。

**01　时间。** `0 63.5 128` 为起点、窗长（秒）和点数。`1 0` 为 km/s 归算速度，非正值关闭归算。首项为 0 时第二项为 s/度。采样点数为 2 至 8192，每组 1 至 101 道。

**02　波数。** 依次为差分阶数 0 至 4、截断容差和源半径比、四个慢度角点、波数采样率及抗混叠因子。用 `0 0 0 0` 自动搜索。`source_radius_ratio=0` 关闭平滑，需重新检查高波数收敛。

**03　边界与滤波。** 自由表面开关 0 保留反射，1 去除，2 加振幅修正且只允许地表。接着写路径开关与深度、部分波过滤段数及各段上下界和剔除码（1、2、3、4 依次为上行 P、下行 P、上行 SV、下行 SV）。

**04　源谱与仪器。** 写时长和类型，类型 0 再写样点数与列表。随后给复增益、零点数和复数列表、极点数和复数列表。零、极点各不超过 10 个。

**05　基本源。** 六个源开关和六个名称按第 6 节排列。五个物理量开关依次对应运动、体积应变、应变、应力、旋转。只求应力用 `0 0 0 1 0`。类型 1 此时得到应力率，类型 2 得到应力。

**06　附加合成。** 0 关闭。1 后接六个矩张量值和文件名前缀。2 后接各向同性、CLVD、双力偶矩及走向、倾角、滑动角和前缀。3 后接北东下力（N）和前缀。随后给方位开关及角度（度），0 共用一个角，其余逐道给定。若六个基本源全关只开启附加合成，程序会读取已有同名 ASCII 基响应，须保持距离和深度顺序一致。

**07　模型。** 展平开关后给三个分辨率和模型行数，再按行写序号、深度、P 速、S 速、密度、$Q_P,Q_S$。最后给接收侧模型行数，0 共用源侧结构，否则继续给相同格式的记录。

## 15  Python 建库与应力读取

在已安装本地 pygrnwang 的环境中，从仓库根目录运行以下脚本。使用全新的输出目录。路径示例使用随仓库提供的六列模型。默认按接收深度合并，同一震源的两个距离组各调用一次 Fortran。

```python
from pathlib import Path
import numpy as np
from pygrnwang.create_qseis2025_bulk import (
    pre_process_qseis2025, create_grnlib_qseis2025_sequential,
    check_grnlib_qseis2025,
)
from pygrnwang.read_qseis2025 import seek_qseis2025

if __name__ == "__main__":
    root = Path.cwd()
    model = root / "docs/_static/comparisons/2026-09-15/model-ak135fc.nd"
    out = root / "examples/output/qseis2025_depth_demo"
    assert model.is_file() and not out.exists()
    lib = str(out)
    pre_process_qseis2025(
        processes_num=2, path_green=lib, path_nd=str(model),
        event_depth_list=[10], receiver_depth_list=[0, 3, 7, 13, 20, 24],
        receiver_depth_mode="multi", receiver_depth_batch_size=None,
        dist_range=[15, 45], delta_dist=15, N_each_group=2,
        time_window=31.5, sampling_interval=0.5,
        output_observables=[1, 1, 1, 1, 1],
        flat_earth_transform=True, earth_model_layer_num=24,
        wavelet_type=2, wavelet_duration=4, time_reduction_velo=8.0,
        source_radius_ratio=0.05, wavenumber_sampling_rate=12,
        eps_estimate_wavenumber=1e-6,
    )
    create_grnlib_qseis2025_sequential(lib, remove_pd=True)
    assert check_grnlib_qseis2025(lib, check_values=True) == []
    stress = seek_qseis2025(
        path_green=lib, event_depth_km=10, receiver_depth_km=7,
        az_deg=37, dist_km=30, srate=2, output_type="stress",
        focal_mechanism=[1e16, 2e16, 3e16, 4e16, 5e16, 6e16],
        rotate=True, pad_zeros=True,
    )
    assert stress.shape == (6, 64) and np.isfinite(stress).all()
    print(stress.shape, np.max(np.abs(stress), axis=1))
```

读取结果为 6 行、64 列，单位为 Pa。按 `EE EN EU NN NU UU` 排列，实测各行绝对峰值约为 10648、5732、9256、8756、15045、14294 Pa。`pad_zeros=True` 将归算时间按最邻近采样点补零对齐。示例中的矩张量仅用于数值核对。

已有库可直接从 `seek_qseis2025` 调用开始，令 `lib` 指向库根目录。要改为应力率，设置 `output_type="stress_rate"`。读取其他量时需在建库时打开对应开关。

## 16  存储、并行与内存预算

预处理保留逐深度 `grn.inp`、`group_list.pkl`、`green_lib_info.json`、`noQ.nd` 和各深度对的 `tp_table.bin`、`ts_table.bin`。深度目录保留两位小数，节点须按升序给出且舍入后互不冲突。第 15 节的应力文件示例为 `10.00/7.00/0_0/grn_szz.bin`。

### 记录布局与续算

距离全局索引 $i$ 从零开始。组号为 $\lfloor i/N_g\rfloor$，组内道号 $u=i\bmod N_g$，$N_g=$ `N_each_group`。每个分量文件按距离、基本源、时间存储 float32。源索引 $b$ 的样点 $n$ 的字节偏移为

$$
\operatorname{offset}=4[(u n_b+b)n_t+n],\quad n_b=\begin{cases}2&\text{ss, ds}\\4&\text{ex, ss, ds, cl}.\end{cases}\tag{44}
$$

已准备好各深度输入时，底层也可调用 `call_qseis2025(10, [0, 3, 7], 0, lib)`。它只处理编号为 0 的距离组并写出 ASCII。修改 `wavelet_type=0` 的自定义样值时，同批各深度的样值必须完全相同。

第 12 节的横向组仅存两个基本源。读取器逐分量优先选二进制，缺失时读取 ASCII。`interpolate_type=1` 对源深、接收深度、距离进行三线性插值，再合成和旋转。返回的网格信息仍指最近点。速率与积分量的转换在重采样后进行。

串行入口可换成 `create_grnlib_qseis2025_parallel`。MPI 只预处理一次，再由各进程调用 `create_grnlib_qseis2025_parallel_multi_nodes`。临时输出按编号校验后写回原深度目录。`check_finished=True` 跳过完整批次，缺项时按原批次重算，仅发布不完整深度。改变模型或批次须重新建库，标记不验证输入来源。

### 单进程内存

$n_c$ 为实际保留的源与分量组合数，$B$ 为内部批量，$n_r$ 为道数。复双精度按 16 字节计算。主要数组的字节数和批量上限为

$$
\begin{aligned}M_{\rm bank}&=16n_fn_r n_c B,\quad B_{\max}=\max(1,\lfloor2^{26}/(n_fn_r n_c)\rfloor),\\ M_{\rm grns}&=16n_f n_r(19)(7),\quad M_{\rm field}=16(6)(6)B(512+2p_d).\end{aligned}\tag{45}
$$

同一距离列内相同距离共用贝塞尔表，缓存最多 256 MiB，超出的波数现场计算。频谱缓存约按 1 GiB 分批。积分工作区、静态 FFT 数组、模型与 Python 另计。`memory_per_job_gb=1.4` 只用于预警。并行进程独立占用内存，内存不足时可减小进程数、批量或每组道数。

## 17  精度验证与加速评估

保持第 15 节参数不变，为 `multi`、`grouped` 和 `single` 分配不同库根目录。基准采用 pygrnwang 提交 `bdf4d2a` 未修改的 Fortran 源码逐深度运行。两版 Windows 程序使用相同的 gfortran 编译选项 `-O3 -static -std=legacy -ffixed-line-length-none`。

### 误差定义与结果

同一物理量的所有基本源、分量、距离组、深度和采样点按相同次序拼接。用基准值作分母，先将 float32 转为 float64。零参考信号应报告绝对误差。不同物理量的单位不同，分别统计。

$$
E_{\rm rel}=\frac{\|G_{\rm test}-G_{\rm ref}\|_2}{\|G_{\rm ref}\|_2},\qquad S=\frac{\operatorname{median}(t_{\rm ref})}{\operatorname{median}(t_{\rm test})}.\tag{46}
$$

```python
def relative_l2(reference, candidate):
    a = np.asarray(reference, dtype=np.float64).ravel()
    b = np.asarray(candidate, dtype=np.float64).ravel()
    assert a.shape == b.shape and np.isfinite([a, b]).all()
    if np.linalg.norm(a) == 0:
        raise ValueError("Zero reference, use an absolute error")
    return np.linalg.norm(b - a) / np.linalg.norm(a)
```

六深度算例中，`multi` 的位移、体积应变、应变、应力和旋转格林函数相对差异依次为 **0.1643%、0.1480%、0.1076%、0.1068%、0.1014%**。`grouped` 和 `single` 各自的 228 个二进制文件均与基准逐字节一致。这些数值只适用于该模型、频带和离散参数。

### 速度和可重复性

交替先后顺序运行三轮，包含进程启动与 ASCII 写出，不计 Python 调度、走时表和二进制转换。基准 12 次启动耗时 6.944、7.038、6.751 s，`multi` 两次启动耗时 2.935、2.798、2.891 s。中位数之比为 **2.40 倍**。

若一次求解的共享传播成本为 $P$，每个深度独立积分、变换和写出成本为 $C$，理想加速约 $B(P+C)/(P+BC)$。新增接收节点、最高波数增大、内存分批和磁盘吞吐都会改变实测值。多进程和本机双进程 MPI 的五类输出已与顺序计算逐值核对。

## 18  特殊情形与排错

### 轴线、界面与流体

$r=0$ 且接收点与源等深时拒绝计算。不同深度的轴线上，由 $J_0(0)=1$、$J_1(x)\sim x/2$ 和 $J_2(x)\sim x^2/8$ 求极限。`qswvint.f` 对三个水平应变分量直接使用第 10 节的 $y_l$。设 $D_0=k(y_2+y_3)/2,\ D_2=ky_2/2$，则代码分支为

$$
(\varepsilon_{\theta\theta},\varepsilon_{rr},\varepsilon_{r\theta})=\begin{cases}(-D_0,-y_8+D_0,y_9/2+cD_0)&m=0,\\(0,0,0)&m=1,\\(-D_2,D_2,-cD_2)&m=2.\end{cases}\tag{47}
$$

$m=0$ 时横向输出被屏蔽。上述轴上分支没有另乘 $d^{-2p_d}$。零距离与差分同时使用时，用 $p_d=0$ 和小正距离交叉验证。源面取上侧解，精确落在材料界面的节点材料索引按下层判断。研究界面应力时分别计算界面上下邻近点。

当输入 $v_S\le0.05v_P$ 时，程序将其替换为 $0.045v_P$ 并设置流体掩码。传播时采用动态基，对反向 SV 行和相应耦合项投影，接收基也作投影。SH 步进仍存在。应核对海洋接收点的运动输出掩码及近似的适用性。

### 如何定位差异

**速度。** 查 `.finished` 的 `Depth batch`。路径或部分波过滤、独立接收侧结构、模式 2 表面修正以及复用旧基响应时逐深度求解。`GROUPED` 在各深度网格都不同时也可能只得到单深度批次。

**波形。** 依次检查源张量顺序、展平距离、归算起点、波形类型和输出单位。用自由表面牵引接近零、体应变等于应变迹、轴对称源无横向响应作自检。再分别改变波数采样率、截断容差、时间窗和源半径。源半径还改变物理平滑尺度。

**中断。** 查 `.failed`、源面匹配警告和文件完整性。保留相同网格后再续算。`lmax=500` 限制均匀层数，`nbsjmax=80000` 限制波数点数。改变 `qsglobal.h` 后需重新编译。

## 19  分量速查与源码索引

### 文件扩展名与 Python 输出名

下表按 Fortran 内部编号排列。扩展名中的 `t` 表示横向，`tt` 单独作为运动扩展名时表示横向运动。`tv` 为体积应变或其速率。`volume` 返回体积应变，当前 Python 接口无单独的 `volume_rate` 选项。

```text
 1- 3   tz   tr   tt                   disp / velo / acce
 4      tv                             volume
 5-10   ezz  ezr  ezt  ett  err  ert   strain / strain_rate
11-16   szz  szr  szt  stt  srr  srt   stress / stress_rate
17-19   oz   or   ot                   rota / rota_rate
```

合成后位移、速度、加速度单位依次为 m、m/s 和 m/s²。体积应变和应变无量纲，应力为 Pa，旋转为 rad。速率另除以秒。四个矩源每深度共 $12\times4+7\times2=62$ 个文件，另加两个单力的 31 个文件，故六深度全输出为 $6\times93=558$ 个波形文件。

### 从公式定位实现

**模型与时间窗。** `qsgetinp.f` 读取参数并执行 `qscut` 和 `qsfilters`。`qssublay.f` 细分渐变层，`qslayer.f` 插入节点。`qsmain.f` 负责批量、输出索引和频谱装配。

**传播。** `qsqmodel.f`、`qswaveno.f` 形成复模量和垂直波数。`qsve2am.f`、`qsam2ve.f`、`qsmatrix0.f` 和 `qshksh.f` 实现换基和推进。`qssource.f` 产生跳量。多深度入口 `qsmulti.f` 与单深度入口 `qskern.f` 分别调用相应算法。

**积分与合成。** `qswvint.f`、`qsbsj.f`、`taper.f` 执行空间积分，`qsmultis.f` 组合震源，`qswavelet.f` 和 `qsfftinv.f` 恢复时间序列。`create_qseis2025_bulk.py` 与 `create_qseis2025.py` 建库。`read_qseis2025.py`、`_qseis.py` 和 `geo.py` 负责读取、时间轴和旋转。

### 方法出处与版本范围

稳定传播方法背景见 Wang, R. (1999). A simple orthonormalization method for stable and efficient computation of Green’s functions. Bulletin of the Seismological Society of America, 89(3), 733–741. DOI 10.1785/BSSA0890030733。本手册介绍的多深度反向恢复、批量调度与文件约定适用于 pygrnwang 随附的 QSEIS2025 源码。
