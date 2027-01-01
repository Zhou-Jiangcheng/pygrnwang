# EDCMP 从断层滑动到静态形变的推导

EDCMP 计算同一观测深度各点的位移及其空间导数。分层介质中，程序逐个子断层插值并叠加 [EDGRN 格林函数](edgrn-derivation.md)。均匀半空间中，程序直接求每个矩形源或点源的解析解。两条路径均可输出位移、应变、应力和倾斜。[计算示例](edgrn-edcmp.md)采用分层模型。

## 1. 断层几何与滑动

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

## 2. 静力平衡与等效力矩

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

## 3. 断层面上的中点求积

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

## 4. 用三张表表示五个独立震源分量

`edcgrn.f` 读取的 `edgrn.ss`、`edgrn.ds` 和 `edgrn.cl` 具有相同的表头

$$
(n_r,r_1,r_2,n_z,z_1,z_2,z_r,\lambda_r,\mu_r).
\tag{9}
$$

下标 1 和 2 分别代表网格的起点和终点。程序先读取一个震源深度的全部半径，再读取下一深度。EDCMP 检查三张表的网格、观测深度 $z_r$ 和接收层拉梅常数是否一致。长度和弹性模量分别用 m 和 Pa。单位位错体积下，两张剪切源表的每个节点包含十个量，按文件顺序写为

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

这就是 `pmoment` 的五个元素。EDGRN 的单位位错体积解已包括源层剪切模量，查表叠加时若再将式 (11) 乘以 $\mu_s$，会重复计入震源刚度。

## 5. 插值与方位角依赖关系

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

若 $r>r_2$ 或 $z_s'\notin[z_1,z_2]$，EDCMP 发出警告并跳过该项。当 $r\le r_1$ 时取首个径向节点。记 $i=1+\lfloor u\rfloor$，$j=1+\lfloor v\rfloor$，$a=u-i+1$，$b=v-j+1$。对每个表中物理量 $F$，先沿半径再沿深度作线性插值，得到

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

保持 $r$ 和 $z_s'$ 不变，对式 (15) 第一行求方位导数。由 $A_s'=2B_s$ 和 $A_d'=-B_d$ 得

$$
g_r=\partial_r u_z,\qquad
g_\theta=\frac{2 B_s\bar u_{z,\rm ss}-B_d\bar u_{z,\rm ds}}{r}.
\tag{16}
$$

径向导数 $g_r$ 来自各表最后一列，按式 (15) 加权求和。直接对分段线性插值的位移求导会得到不同的径向导数。

**轴线上。** 当 $r_1=0$ 且 $z_r$ 落在网格内，与最近震源深度节点相距不超过 $0.01\Delta z$ 时，`edcgrn.f` 用该深度第二个半径的值替代第一个。这一步只对一个表格节点作正则化。叠加时若恰有 $r=0$，程序虽取 $\theta=0$，但式 (16) 中仍会除以 $r$，应避免使用这组几何关系下的倾斜值。源、检深度不同时，可从多个方位逼近轴线检验光滑极限。点源与接收点完全重合时，解具有奇性。

## 6. 直角坐标系中的应变、倾斜与应力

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

## 7. 均匀半空间的解析解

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

半空间解还需叠加一个无体力场，使其地表牵引抵消式 (23) 产生的牵引。在水平傅里叶域中，以向上为正的 $Z\le0$ 为坐标，向深部衰减的剪切模态正比于 $e^{k_h Z}$。水平与竖直位移耦合使静态特征方程在 $k_h$ 处有二重根，产生额外的 $Z e^{k_h Z}$ 项。因此镜像贡献中除反射项外还包含乘以观测高度的项。[Okada（1992）式 1–3 和表 2–9](https://www.bosai.go.jp/e/pdf/Okada_1992_BSSA.pdf) 给出了这些项的解析结果。以下仅展开 EDCMP 使用的两个剪切分量。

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

接收点与点源重合或落在断层边缘时，子程序可能返回 `IRET=1` 及零分量，外层仍继续叠加。这种零值不能解释为真实响应为零。Okada 接口的输入和返回量为单精度，内部表达式和 EDCMP 的结果累加使用双精度。

## 8. Python 的五组基元机制与物理单位

`create_edcmp.py` 将接收点置于坐标原点的正北方向，分别运行五组机制。将下列角度代入式 (1)–(4) 即可得到各单位矩张量。记 $E_{ij}=\mathbf e_i\mathbf e_j^T$，当 $i\ne j$ 时记 $B_{ij}=E_{ij}+E_{ji}$。

| `mt_ind` | 走向、倾角、滑动角（°） | 参考坐标系中的单位矩张量 |
| --- | --- | --- |
| 0 | 315, 90, 0 | $E_{11}-E_{22}$ |
| 1 | 0, 90, 0 | $B_{12}$ |
| 2 | 0, 0, 180 | $B_{13}$ |
| 3 | 0, 45, −90 | $E_{22}-E_{33}$ |
| 4 | 0, 0, 90 | $B_{23}$ |

分层建库采用边长 1 m、滑动 1 m 的正方形，指定深度对应上边缘。若只划分一个子断层，其中心加深 $\tfrac12\sin\delta$ m。均匀模型建库采用 1 m³ 点源。即使介质参数相同，近断层处这两种震源表示也会产生差异。

对方位角为 $\psi$ 的接收点，先用式 (17) 将北、东、下坐标的震源矩张量旋转到正北剖面参考系，$M'=Q(\psi)^T M Q(\psi)$。默认 `check_convert_pure_dp=True` 提取双力偶并重建单位矩张量 $m$。取 `False` 时用 $m=M'/\sqrt{M':M'/2}$。对于无迹矩张量，五个权重为

$$
\begin{aligned}
\mathbf w&=(m_{11},m_{12},m_{13},m_{11}+m_{22},m_{23}),\\
\mathbf v&=\sum_{j=0}^4 w_j\,\mathbf v^{(j)} .
\end{aligned}
\tag{37}
$$

这是因为基元 0 和 3 合成后的对角项为 $(m_{11},m_{22},-m_{11}-m_{22})$。这组基无法独立表示各向同性矩。Python 的五个权重对应五次独立计算，式 (11) 则在每次分层计算内部组合三张 EDGRN 表的角向响应。

读取器选取最接近的震源深度、接收深度和震中距节点。式 (13) 的双线性插值发生在**建库时的 Fortran 程序内部**。正北剖面的位移 $(v_x,v_y,v_z)$ 转为 $(R,T,U)=(v_x,-v_y,-v_z)$。张量的两个指标均用 $J_0=\mathrm{diag}(1,-1,-1)$ 变换。输出东、北、上分量时继续施加旋转

$$
\begin{aligned}
B&=\begin{pmatrix}
\sin\psi&-\cos\psi&0\\
\cos\psi&\sin\psi&0\\
0&0&1
\end{pmatrix},\\
\mathbf u_{\rm ENU}&=BJ_0\mathbf v,\\
\sigma_{\rm ENU}&=(BJ_0)\sigma_{\rm ref}(BJ_0)^T .
\end{aligned}
\tag{38}
$$

应变按相同的张量规则变换。倾斜只用上式的水平子矩阵，保留式 (19) 中沿深度向下求导的约定。

| 物理量 | EDCMP 文件中 $x,y$ 之后的列 | Python `rotate=True` | 物理缩放后的单位 |
| --- | --- | --- | --- |
| 位移 | $x,y,z$ | E、N、U | m |
| 应变 | $xx,yy,zz,xy,yz,zx$ | EE、EN、EU、NN、NU、UU | 无量纲 |
| 应力 | $xx,yy,zz,xy,yz,zx$ | EE、EN、EU、NN、NU、UU | Pa |
| 倾斜 | $\partial_z u_x,\partial_z u_y$ | E、N | rad |

即使震源机制输入中含有地震矩，读取器也会将其归一化。若 `times_mu=False` 且未传入面积和滑动量，需将返回的核乘以单位为 N m 的 $M_0$。读取器已除以震源剪切模量 $\mu_s=10^9\rho V_S^2$（Pa），其中密度用 g/cm³，速度用 km/s。`model_name` 应与建库的震源介质一致。另一种做法是取 `times_mu=True`，将单位位错体积响应乘以 $10^6 A_{\rm km^2}D_{\rm m}$。批量接口可用 `area_km_sq_arr` 和 `slip_m_arr` 同时施加这两个因子。两种缩放方法选用一种即可。

## 9. 程序对照与检验

| 文件或子程序 | 功能 | 对应公式 |
| --- | --- | --- |
| `edcmain.f` | 读入离散台站、剖面或网格，选择介质模型 | (1)–(2)、(9)、(24) |
| `edcdisc.f` | 确定子断层中心与五个震源权重 | (1)–(2)、(6)–(8)、(11) |
| `edcgrn.f` | 读表、插值、叠加、旋转并求倾斜 | (9)–(19) |
| `okada.f`、`dc3d.f`、`dc3d0.f` | 转到断层坐标系，求解析解和导数，再转回原坐标系 | (21)–(36) |
| `edcoutput.f` | 将应变转为应力并按选项输出 | (19)–(20) |
| `create_edcmp.py`、`read_edcmp.py` | 建立并组合五种参考震源机制 | (37)–(38) |

可用 $\phi=\gamma=0$、$\delta=90^\circ$ 的直立走滑断层检验方位权重。式 (11) 只留下 $p_1=P$。在子断层正北方向，式 (14) 给出 $A_s=0$、$B_s=P$，式 (15) 只保留切向组。滑动反号时各项响应均应反号。

检验均匀模型时，应在两条 Fortran 路径中设置相同的矩形源，或设置相同位置和位错体积的点源。Python 默认建库时，分层路径使用边长 1 m 的正方形，均匀路径使用点源。应避开断层边缘，检查运行警告，并分别改变表格间距和断层离散尺度。

仅靠网格加密无法保证结果收敛到解析解。对固定的源检几何，EDGRN 对数值积分谱采用的平滑半径仍有 $0.01\max(|z_s-z_r|,r)$ 的下限。薄层还可能进入小 $|kh|$ 的 P–SV 传播分支。应采用独立解检验这两项影响。传播矩阵和第 8 节的平滑规则见 [EDGRN 数学推导](edgrn-derivation.md)。

分层算法依据 [Wang、Lorenzo-Martín 与 Roth（2003）](https://doi.org/10.1016/S0098-3004%2802%2900111-5)。[日本防灾科研所 DC3D 和 DC3D0 说明](https://www.bosai.go.jp/information/dc3d_e.html)给出了通用解析解的震源约定与补充推导。
