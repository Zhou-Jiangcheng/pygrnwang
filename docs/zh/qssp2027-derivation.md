# QSSP2027 数学推导

对每个频率和球谐度，求解径向方程，在每批接收深度上完成一次源面匹配，再通过角向求和得到各台站的波场。球谐截断度决定保留的径向频谱范围，差分阶数决定角向级数的求和方式。

[使用指南](qssp2027.md) · [Fortran 源码](https://github.com/Zhou-Jiangcheng/qssp2027) · [有限断层合成](finite-fault.md)

[自引力波动方程](#qssp-waves) → [径向传播](#qssp-propagation) → [球谐截断](#qssp-cutoff) → [球谐求和](#qssp-sum) → [波形合成](#qssp-synthesis) → [分层重力](#qssp-gravity) → [程序对照与文献](#qssp-code)

(qssp-waves)=
## 自引力地球中的波动方程

### A1  从动量守恒到自重力弹性波方程

取随物质运动的体积 $\mathcal V(t)$，外法向为 $\mathbf n$。用 $\varrho$、$\mathbf v$、$\boldsymbol\Sigma$ 和 $\Psi$ 表示瞬时密度、速度、拉应力为正的总应力及引力势。取引力加速度为 $+\nabla\Psi$，$\mathbf f$ 为单位体积外力。忽略地球自转和背景流动。

$$
\frac{d}{dt}\int_{\mathcal V}\varrho\mathbf v\,dV=\int_{\partial\mathcal V}\boldsymbol\Sigma\mathbf n\,dS+\int_{\mathcal V}(\varrho\nabla\Psi+\mathbf f)\,dV .\tag{A1}
$$

由质量守恒把左边写为物质加速度的体积分。用散度定理处理牵引力，再利用控制体的任意性，得到局部方程及引力势的泊松方程。

$$
\varrho\frac{D\mathbf v}{Dt}=\nabla\cdot\boldsymbol\Sigma+\varrho\nabla\Psi+\mathbf f,\qquad \nabla^2\Psi=-4\pi G_N\varrho .\tag{A2}
$$

静止参考态的应力为 $-p_0 I$，密度为 $\rho(r)$。半径向外，$g>0$ 表示向内的重力大小。由静力平衡和径向泊松方程得到

$$
\Psi_0'=-g,\qquad p_0'=-\rho g,\qquad g'+2g/r=\gamma,\qquad\gamma=4\pi G_N\rho .\tag{A3}
$$

记 $\delta$ 为固定空间点处的扰动，$\Delta_m$ 为随质点的扰动。位移为 $\mathbf u$，$u_r=\mathbf u\cdot\mathbf e_r$。体积比的一阶展开为 $1+\nabla\cdot\mathbf u$。结合 $\Delta_m=\delta+\mathbf u\cdot\nabla$ 对背景量的作用，得

$$
\delta\rho=-\nabla\cdot(\rho\mathbf u),\quad \delta\boldsymbol\Sigma=\boldsymbol\tau-\rho g u_r I,\quad \boldsymbol\tau=\Delta_m\boldsymbol\Sigma .\tag{A4}
$$

设 $\phi=\delta\Psi$。从式（A2）减去静力平衡式，保留一阶项。加速度为 $\ddot{\mathbf u}$，引力体积力的变化包含密度变化与势梯度变化两项。

$$
\begin{aligned}\rho\ddot{\mathbf u}&=\nabla\cdot\boldsymbol\tau-\nabla(\rho g u_r)+g\mathbf e_r\nabla\cdot(\rho\mathbf u)\\&\quad+\rho\nabla\phi+\mathbf f,\\\nabla^2\phi&=4\pi G_N\nabla\cdot(\rho\mathbf u).\end{aligned}\tag{A5}
$$

式（A5）中的压力平流项来自初始静水应力。若忽略它，径向方程中的密度导数无法抵消，流体的水平动量关系也会改变。

### A2  各向同性本构与球谐投影

取时间因子 $e^{\mathrm i\omega t}$，故 $\partial_t^2\mapsto-\omega^2$。各向同性线性本构将随质点应力增量写成应变的函数。频域的 $\lambda,\mu$ 可为复数，见式（4）和（5）。

$$
\boldsymbol\epsilon=\tfrac12[\nabla\mathbf u+(\nabla\mathbf u)^T],\qquad\boldsymbol\tau=\lambda(\nabla\cdot\mathbf u)I+2\mu\boldsymbol\epsilon .\tag{A6}
$$

作为检验，令 $g=\phi=0$，在无源均匀层内展开应力散度。再分别取散度和旋度，令 $d_v=\nabla\cdot\mathbf u$、$\mathbf c=\nabla\times\mathbf u$，得到

$$
\begin{aligned} -\rho\omega^2\mathbf u&=(\lambda+\mu)\nabla d_v+\mu\nabla^2\mathbf u,\\ (\nabla^2+\rho\omega^2/K)d_v&=0,\qquad(\nabla^2+\rho\omega^2/\mu)\mathbf c=0 .\end{aligned}\tag{A7}
$$

这里 $K=\lambda+2\mu$ 是纵波模量，第二个标量波数只适用于固体。球对称变系数问题需保留应力散度。对单位球谐 $Y=Y_{\ell m}$ 取 $\mathbf P=\nabla_S Y$ 和 $\mathbf T=\mathbf e_r\times\mathbf P$。球面分部积分给出

$$
\begin{aligned}\nabla_S\cdot\mathbf P&=-LY,\qquad\nabla_S\cdot\mathbf T=0,\quad L=\ell(\ell+1),\\\langle\mathbf P,\mathbf T\rangle&=0,\quad\|\mathbf P\|^2=\|\mathbf T\|^2=L\|Y\|^2 .\end{aligned}\tag{A8}
$$

切向场可分解为梯度和旋转梯度，径向场按 $Y$ 展开。介质只随 $r$ 变化，故角向投影后每个 $(\ell,m)$ 独立。令 $\mathbf u=U Y\mathbf e_r+V\mathbf P+W\mathbf T$，$\phi=\Phi Y$。在局部正交基内求导，径向单位向量沿切向的导数产生 $1/r$ 项。

$$
\begin{aligned}\epsilon_{rr}&=U'Y,\quad 2\boldsymbol\epsilon_{rS}=[V'+(U-V)/r]\mathbf P+(W'-W/r)\mathbf T,\\r\boldsymbol\epsilon_{SS}&=UY I_S+V\nabla_S\nabla_S Y+W\,\operatorname{sym}\nabla_S\mathbf T .\end{aligned}\tag{A9}
$$

$I_S$ 为切平面单位张量，$\operatorname{sym}$ 取对称部分。对式（A9）取迹并代回式（A6），即得式（7）和（8）的 $D,E,F,G$，其中 $\boldsymbol\tau_{rS}=F\mathbf P+G\mathbf T$。

### A3  径向和切向动量的逐项化简

记 $SY$ 为水平应力的迹，$H_S\mathbf P+J\mathbf T$ 为水平应力的单位球面散度。单位球曲率为 1，交换协变导数得 $\operatorname{div}_S\nabla_S\nabla_SY=(1-L)\mathbf P$。旋转梯度无散度，故 $2\operatorname{div}_S\operatorname{sym}\nabla_S\mathbf T=(2-L)\mathbf T$。代入式（A9）可得

$$
\begin{aligned}S&=2\lambda D+2\mu(2U-LV)/r,\\H_S&=\lambda D+2\mu[U+(1-L)V]/r,\qquad J=\mu(2-L)W/r .\end{aligned}\tag{A10}
$$

沿径向求导时球面面积正比于 $r^2$。切向平衡还含一项由基向量变化引起的切向牵引除以 $r$。三方向上应力散度的投影为

$$
\begin{aligned}(\nabla\cdot\boldsymbol\tau)_r&=[(r^2E)'/r^2-(S+LF)/r]Y,\\(\nabla\cdot\boldsymbol\tau)_S&=(F'+3F/r+H_S/r)\mathbf P+(G'+3G/r+J/r)\mathbf T .\end{aligned}\tag{A11}
$$

把式（A5）中三项引力与静水应力的贡献记为 $\rho(b_rY\mathbf e_r+b_S\mathbf P)$。展开导数后 $\rho' g U$ 抵消。利用式（A3）得

$$
\begin{aligned}b_r&=\Phi'+gD-g'U-gU'=\Phi'+(4g/r-\gamma)U-gLV/r,\\b_S&=(\Phi-gU)/r .\end{aligned}\tag{A12}
$$

在源面以外令 $\mathbf f=0$，比较三个正交方向的系数。环型分量无引力项，立即得到式（10）。球型牵引满足

$$
\begin{aligned}(r^2E)'&=r(S+LF)-\rho r^2(\omega^2U+b_r),\\(r^2F)'&=-r(F+H_S)-\rho r^2(\omega^2V+b_S).\end{aligned}\tag{A13}
$$

由式（9）得 $KD=E+2\mu(2U-LV)/r$。令 $A=\lambda/K$、$B=\mu(1+2A)$，把式（A10）化为

$$
\begin{aligned}S&=2AE+2B(2U-LV)/r,\\H_S&=AE+\{2BU-2\mu[2L(1-\mu/K)-1]V\}/r .\end{aligned}\tag{A14}
$$

将式（A14）与 $\Phi'-\gamma U=X-(\ell+1)\Phi/r$ 代入式（A13），乘 $r$ 并用式（11）换元，即为式（12）的第二、四行。第一、三行由乘积求导直接得到。

### A4  位势通量、流体消元和界面条件

将式（A5）的泊松方程投影到 $Y$。令 $X=\Phi'+(\ell+1)\Phi/r-\gamma U$，对 $r^2X$ 求导，使用 $L+\ell+1=(\ell+1)^2$，得到

$$
\begin{aligned}(r^2\Phi')'-L\Phi&=(r^2\gamma U)'-r\gamma LV,\\(r^2X)'&=(\ell+1)rX+r\gamma[(\ell+1)U-LV].\end{aligned}\tag{A15}
$$

将第二行写为 $r(rX)'+rX$ 即得式（12）的末行。零阶没有水平谐波。由第一行和球心正则性得 $\Phi'=\gamma U$，位势的加法常数由边界及震源匹配确定。

在无黏流体中 $\mu=0$，故 $F=G=0$、$S=2E$、$H_S=E$。对 $\ell>0$，式（A13）的切向式确定应力。令 $a=rU$、$b=rV$、$p=\Phi$、$h=E/\rho$。用 $E=\rho v_P^2D$ 和散度定义得到

$$
h=gU-\omega^2 b-p,\qquad a'=-a/r+Lb/r+rh/v_P^2 .\tag{A16}
$$

径向式中的 $2E/r$ 与 $S/r$ 抵消。令 $\beta=(\ln\rho)'$，由 $E'/\rho=h'+\beta h$ 得

$$
\begin{aligned}h'+\beta h&=-\omega^2U-p'-g(D-U')+g'U,\\h'&=g'U+gU'-\omega^2b'-p',\\\omega^2b'&=\omega^2 U+(\beta+g/v_P^2)h .\end{aligned}\tag{A17}
$$

令 $N_b^2=-g(\beta+g/v_P^2)$，代入式（A16）消去 $h$，得到式（14）。消元要求 $\omega\ne0$，零实频点可由式（2）的非零复频移处理。程序使用的有效浮力频率见附录 B1。

无面源的界面上，以方括号表示浅侧减深侧。跨界面积分泊松方程和动量方程，结合位势及法向位移连续性，在流固界面得到

$$
[U]=[E]=[\Phi]=0,\quad [\Phi']=[\gamma U],\quad [X]=0,\qquad F_{\rm solid}=G_{\rm solid}=0 .\tag{A18}
$$

流固两侧允许切向滑动。焊接固体还要求 $V,W,F,G$ 连续。真空外侧位势随 $r^{-\ell-1}$ 衰减，故自由外表面有 $E=F=G=X=0$。震源面须改用第 6 节的非齐次跳量。

(qssp-propagation)=
## 径向传播与源面匹配

### 1  球对称分层模型与频率采样

固定震源深度后，接收点只是同一边值问题的取值位置。对每个频率和球谐度，先求满足上下边界的解空间，再在源面匹配。接收点随传播过程保存自己的基，最后乘以同一组源系数。由此可同时恢复源面上下的场。

输入深度 $z$ 向下为正，半径 $r$ 向外为正。地球参考半径 $R$、大气厚度 $h_a$ 和源深、接收深度统一换算到米。用下标 $s$ 表示震源，$j$ 表示接收深度。

$$
r=R+h_a-(z+h_a)=R-z,\qquad r_s=R-z_s,\quad r_j=R-z_j .\tag{1}
$$

`qpgetinp.f` 将频谱窗 $T$、输出步长 $d$ 和抑制因子 $0<\eta<1$ 转成内部网格。$N$ 为不小于 $1+\operatorname{nint}(T/d)$ 的最小二次幂，且至少为 4。

$$
\Delta t=\frac{T}{N-1},\quad\Delta f=\frac1{N\Delta t},\quad f_i=\frac{\ln\eta}{2\pi}\Delta f,\quad\omega_k=2\pi(k\Delta f+\mathrm i f_i).\tag{2}
$$

$$
N_f=\min\left(\frac N2,1+\operatorname{nint}\frac{f_{\max}}{\Delta f}\right),\quad 0\le k<N_f,\quad f_c=(N_f-1)\Delta f .\tag{3}
$$

采用正指数逆变换。复频移使前向积分带有衰减因子，每个周期衰减到 $\eta$，逆变换后再补偿。要求至少一个正频率点。

在固体中，`qpqmodel.f` 为 P 和 S 波分别引入复速度。令 $q$ 为对应品质因子，$a$ 为开关控制的对数频散修正。

$$
\tilde v=v(1+a/q)\frac{1+\mathrm i\,{\bf1}_{f>0}/(2q)}{|1+\mathrm i\,{\bf1}_{f>0}/(2q)|},\qquad a=\frac1\pi\ln\frac{\min(1,\max(f,0.00025))}{1}.\tag{4}
$$

关闭频散时取 $a=0$，频率单位为 Hz。设 $\rho$ 为密度，定义复剪切模量、拉梅参数和纵波模量。

$$
\mu=\rho\tilde v_S^2,\quad\lambda=\rho\tilde v_P^2-2\mu,\quad K=\lambda+2\mu.\tag{5}
$$

### 2  球谐展开、位移和牵引力

取单位球面上的标量球谐函数 $Y$，记 $\nabla_S$ 为单位球面梯度，$L=\ell(\ell+1)$。由球面拉普拉斯特征方程和切向旋梯度无散度，位移可分为径向、球型切向和环型切向三部分。环型基的符号须与其源系数配对。

$$
\Delta_S Y=-LY,\quad {\bf u}=U Y{\bf e}_r+V\nabla_S Y+W({\bf e}_r\times\nabla_S Y).\tag{6}
$$

径向散度是 $(r^2U)'/r^2$，切向散度为 $-LV/r$。将两者代入各向同性胡克定律，分别取径向正应力与两种切向牵引的系数。撇号表示对 $r$ 求导。

$$
D=U'+(2U-LV)/r,\qquad E=\lambda D+2\mu U'.\tag{7}
$$

$$
F=\mu[V'+(U-V)/r],\qquad G=\mu(W'-W/r).\tag{8}
$$

因此无需用相邻接收点做深度差分。消去 $D$ 并对三个导数求解，在固体中得到

$$
U'=\frac{E-\lambda(2U-LV)/r}{K},\quad V'=\frac F\mu-\frac{U-V}r,\quad W'=\frac G\mu+\frac Wr.\tag{9}
$$

环型运动没有体积变化。切向动量方程为

$$
G'+\frac{3G}{r}+\left[\rho\omega^2-\frac{\mu(L-2)}{r^2}\right]W=0.
$$

代入 $H=rG$ 即得环型系统

$$
r\frac{d}{dr}\binom{W}{H}=\begin{pmatrix}1&1/\mu\\\mu(L-2)-\rho\omega^2 r^2&-2\end{pmatrix}\binom{W}{H}.\tag{10}
$$

$\ell=0$ 时没有环型运动。流体不传递剪切牵引，跨流体连通域的 SH 场为零。自由表面要求牵引为零，内边界取正则解。固体焊接界面保持位移和牵引连续。

### 3  自重力球型系统的推导

令 $\Phi$ 为程序符号下的位势扰动，$g$ 为背景重力加速度，$\gamma=4\pi G_N\rho$。线性质量守恒给出 $\delta\rho=-\nabla\cdot(\rho{\bf u})$。位势满足 $\nabla^2\Phi=-4\pi G_N\delta\rho$。定义缩放状态量以消去密度导数。

$$
x=(rU,r^2 E,rV,r^2 F,\Phi,rX)^T,\qquad X=\Phi'+(\ell+1)\Phi/r-\gamma U .\tag{11}
$$

将泊松方程乘以 $r^2$ 得 $(r^2\Phi')'-L\Phi=(r^2\gamma U)'-r\gamma LV$。代入 $X$ 并展开，得到下式末两行。用上一节的 $U',V'$ 得第一、三行。令 $A=\lambda/K$，$B=\mu(1+2A)$。

令 $S$ 为水平应力迹的球谐系数。由式 (A13) 得 $(r^2E)'=r(S+LF)-\rho r^2(\omega^2U+b_r)$。将式 (A12) 和 (A14) 代入径向与切向动量方程，得到第二、四行。

$$
\begin{aligned}r x_1'&=(1-2A)x_1+x_2/K+LAx_3,\\r x_2'&=(4B-4\rho gr-\rho\omega^2r^2)x_1+2Ax_2\\&\quad+L(\rho gr-2B)x_3+Lx_4+\rho r^2[(\ell+1)x_5-x_6],\\r x_3'&=-x_1+2x_3+x_4/\mu,\\r x_4'&=(\rho gr-2B)x_1-Ax_2-x_4-\rho r^2x_5\\&\quad+[2\mu(2L(1-\mu/K)-1)-\rho\omega^2r^2]x_3,\\r x_5'&=\gamma x_1-(\ell+1)x_5+x_6,\\r x_6'&=\gamma[(\ell+1)x_1-Lx_3]+\ell x_6.\end{aligned}\tag{12}
$$

这是 `qpdifmats.f` 的耦合矩阵。外部位势按 $r^{-\ell-1}$ 衰减，外侧满足 $X=0$。实际写谱的 Q 通道用接收界面上侧的密度从 $X$ 恢复径向导数。

#### 逐项核对径向动量方程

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

### 4  流体、零阶与传播矩阵

流体内 $\mu=0$，切向动量方程成为代数关系。用 $v_P$ 表示有效复声速，$N_b$ 表示有效浮力频率。令 $a=rU,\ b=rV,\ p=\Phi,\ q=rX$，则由径向应力和水平动量的关系消去压力。

$$
r^2 E=\rho(ga\,r-\omega^2 r^2 b-r^2p),\qquad N_b^2=-g[(\ln\rho)'+g/v_P^2].\tag{13}
$$

把 $E=\rho v_P^2D$ 和上式代入连续性与径向平衡，按 `qpdifmatl.f` 得到流体四维系统。大气中的声速和浮力频率还按等温选项及频率修正。

$$
\begin{aligned}a'&=(g/v_P^2-1/r)a+(L/r-\omega^2r/v_P^2)b-rp/v_P^2,\\b'&=(1-N_b^2/\omega^2)a/r+N_b^2(b+p/\omega^2)/g,\\rp'&=\gamma a-(\ell+1)p+q,\qquad rq'=\gamma[(\ell+1)a-Lb]+\ell q.\end{aligned}\tag{14}
$$

$\ell=0$ 时去掉全部切向分量。`qpdifmat0.f` 只积分 $x_1,x_2,\Phi$，保留前述第一、二行中径向项，且 $r\Phi'=\gamma x_1$。源面下方附加一个常数位势自由度。

对一阶系统 $x'=A_\ell x$，令基本矩阵 $F$ 的列为独立解。由 $x_a=F_a c$ 消去常数向量 $c$，得到层传播算子与半群性质。

$$
P_{ba}=F_bF_a^{-1},\quad x_b=P_{ba}x_a,\qquad P_{ca}=P_{cb}P_{ba}.\tag{15}
$$

非耦合分支采用球贝塞尔函数及其稳定比值，耦合分支用径向数值积分。令 $h=\sqrt{(f/f_g)^2+(\ell/\ell_g)^2}$。自重力开启时，$h\le1$ 取耦合解，$h\ge1.2$ 取非耦合解，中间加权。

$$
Y=(1-w)Y_g+wY_0,\quad w=\sin^2\left[\frac{\pi(h-1)}{0.4}\right].\tag{16}
$$

(qssp-depths)=

### 5  稳定传播与多深度恢复

直接连乘 $P$ 会把增长和衰减的解混在一起。设 $B_0$ 为满足外边界或内边界条件的一组列基。向源面推进，每穿过一层都通过右乘 $T_k$ 换基。它包括正交化、波幅缩放和界面约束。

$$
B_{k+1}=P_{k+1,k}B_kT_k,\qquad B_n=P_{n,0}B_0T_0\cdots T_{n-1}.\tag{17}
$$

例如非耦合固体分支将基投影到当前模态系 $C=F^{-1}B$。上边界传播取偶数行，下边界传播取奇数行，选择矩阵记作 $S$。令 $D$ 为对应波幅对角阵，则 $T=(SC)^{-1}D$。这一步把主导子块规范到 $D$。

$$
(SC)T=D,\qquad C T=C(SC)^{-1}D .\tag{18}
$$

当第 $k_j$ 步到达接收界面，保存 $B_{k_j}$。接收点的坐标不再变化，但后续换基仍作用于已保存的列。设 $a$ 是源面匹配系数，回代相邻两层的系数关系 $a_k=T_k a_{k+1}$，得到

$$
C_j=B_{k_j}T_{k_j}\cdots T_{n-1},\qquad x_j=C_j a,\qquad P_{n,k_j}C_j=B_n .\tag{19}
$$

因此每次更新公共基时，只需对已捕获且位于本侧的接收基做同样的右乘，不能再左乘空间传播矩阵。由 $C_j^{(k_j)}=B_{k_j}$ 和下式可归纳证明。

$$
C_j^{(k+1)}=C_j^{(k)}T_k,\qquad P_{k+1,k_j}C_j^{(k+1)}=P_{k+1,k}B_kT_k .\tag{20}
$$

固体向流体转换时，选绝对剪切牵引最大的列 $p$ 为主元。消去其它列的剪切牵引，保存的接收基也做同一消元，随后舍去主元列。耦合分支按每次正交投影和归一化同步更新。

$$
B_i\leftarrow B_i-B_p\,B_{4i}/B_{4p},\qquad C_{ji}\leftarrow C_{ji}-C_{jp}\,B_{4i}/B_{4p}.\tag{21}
$$

### 6  源面匹配与界面约定

恢复物理量时用局部半径解除缩放。令 $B^+,B^-$ 分别表示源面浅侧和深侧的物理基。无体源区域的解满足两端边界条件，源面跳量为浅侧减深侧。把四个独立单位跳量作为右端项一起求解。

$$
D_r=\operatorname{diag}(r^{-1},r^{-2},r^{-1},r^{-2},1,r^{-1}),\qquad B^\pm=D_{r_s}B_n^\pm .\tag{22}
$$

$$
\begin{bmatrix} B^+&-B^-\end{bmatrix}\binom{A^+}{A^-}=J,\qquad J=\begin{bmatrix}I_4\\0_{2\times4}\end{bmatrix}.\tag{23}
$$

固体球型问题的两侧各有三列。`cdsvd500` 解一次六阶方程，得到两个 $3\times4$ 系数块。令 $\mathcal Y_j$ 为该接收层的全部单位跳量响应。

$$
\mathcal Y_j=\begin{cases}D_{r_j} C_j^+ A^+,&z_j<z_s,\\ D_{r_j} C_j^- A^-,&z_j\ge z_s.\end{cases}\tag{24}
$$

等深取深侧，与 `qpsprop.f` 中层号小于源层才取上侧的判断一致。环型解两侧各一列，$J=I_2$，缩放阵为 $\operatorname{diag}(1,1/r)$。流体源选取物理行 $1,2,5,6$，每侧两列，右端仅有两个径向跳量。

零阶位势允许相差常数 $c$。写 $e_i$ 为单位列向量，零阶三行系统为

$$
[B^+,-B^-,-e_3]\begin{pmatrix}a^+\\a^-\\c\end{pmatrix}=[e_1,e_2].\tag{25}
$$

深侧位势须加上 $c$。采用转向点滤波时，在用户指定的下边界重做第二次匹配并减去该解。上侧已归一的接收基可复用，下侧必须以新边界重建。

$$
Y_{\rm band}=Y_{\rm deep\ boundary}-Y_{\rm shallow\ boundary}.\tag{26}
$$

源与接收完全重合时有点源奇性。等深分支只规定源面取值，不能消除奇性。应检验有限源半径与频带的影响。

(qssp-cutoff)=
## 球谐度估算与自适应截断

### 7  倏逝波积分与传播边界

在常速度子层内，径向波数满足 $k_r^2\simeq(\omega/v)^2-L/r^2$。程序估算传播起始层时采用实频率和 $c=\sqrt{\ell\lvert\ell-1\rvert}$。令 $k=2\pi f/v$，截取倏逝区 $a=kr_{\rm lo}<b=\min(c,kr_{\rm hi})$。

$$
I=\int_{r_{\rm lo}}^{b/k}\sqrt{c^2/r^2-k^2}\,dr=\int_a^b\frac{\sqrt{c^2-x^2}}x\,dx .\tag{27}
$$

令 $t=\sqrt{1-(x/c)^2}$，则 $dx/x=-t\,dt/(1-t^2)$。置 $t_a=t(a)$、$t_b=t(b)$，积分为

$$
I=c\int_{t_b}^{t_a}\frac{t^2}{1-t^2}\,dt=c\left[\operatorname{atanh}(t)-t\right]_{t_b}^{t_a}.\tag{28}
$$

在转向点附近直接相减会损失精度。先有理化差值，再用反双曲正切差公式。令 $u=\delta/(1-t_a t_b)$。

$$
\delta=t_a-t_b=\frac{(b-a)(b+a)}{c^2(t_a+t_b)},\quad I/c=u t_a t_b+\sum_{j=1}^\infty\frac{u^{2j+1}}{2j+1}.\tag{29}
$$

`qpdecay.f` 在 $u<0.03$ 时保留到 $u^{11}$。当 $t_a t_b>0.95$ 或 $u>0.9$ 时用对数形式。$k=0$ 时直接使用半径比。

$$
I=c\left[\ln\frac{b(1+t_a)}{a(1+t_b)}-\delta\right],\qquad I_{k=0}=c\ln\frac{r_{\rm hi}}{r_{\rm lo}} .\tag{30}
$$

各层累计衰减超过阈值 $A_*$ 后截断，名义幅度因子为 $e^{-A_*}$。默认 $A_*=24$。该量不能作为最终时序误差上界。大气浮力分支保留原有估计。

公共传播区间从最浅和最深接收层向外延伸，同时覆盖源层。SH 仅限相连固体区域。当最大慢度与两个球谐度参数均为正、容差为零时，取各深度低频起始度的最大值 $\ell_0$，按原式截断。

$$
\ell_u=\min(\ell_{\rm cut},\max(\ell_0,\lfloor 2\pi R f_c p_{\rm cut}\rfloor)),\quad \ell_f=\min(\ell_u,\ell_0+\lfloor(\ell_u-\ell_0) f/f_c\rfloor).\tag{31}
$$

#### 估算每个频率的初始截断度

传播边界决定给定球谐度时沿半径计算到哪一层。球谐截断决定给定频率时需要算到多少度。设震源和第 $j$ 个接收点的半径分别为 $r_s,r_j$，记 $\lambda_\ell=\ell(\ell+1)$。由式（A8）中球面拉普拉斯算子的特征值，水平波数为 $\sqrt{\lambda_\ell}/r$。对非零频率，径向传播的条件为

$$
k_r^2\simeq(2\pi f/v)^2-\lambda_\ell/r^2\ge0
\quad\Longrightarrow\quad
\frac{\sqrt{\lambda_\ell}}{2\pi f}\le\frac{r}{v}.\tag{31a}
$$

若要求波在整条径向路径上均能传播，最严格的约束来自最小的 $r_i/v_i$。程序在源与接收点之间检查界面两侧可用的速度，固体用 $v_S$，流体用 $v_P$。角射线参数除以 $r_s$ 即为源处水平慢度。沿用 SPGRN 的估算方法，保留 25% 余量，并覆盖同批所有接收深度。

$$
p_{sj}=\frac{1.25}{r_s}\min_{i\in\mathcal I_{sj}}\frac{r_i}{v_i},
\qquad p_s=\max_j p_{sj},\qquad K(f)=\lceil 2\pi R f p_{\rm cut}\rceil .\tag{31b}
$$

给定正的最大慢度时，用它代替 $p_s$。一般取 $p_{\rm cut}=p_s$。若最小转向深度所在层的层号比源层至少大 2，令 $t=r_{\rm turn}/R$，用该层顶面的半径与波速取 $p_{\rm cut}=\min(p_s,t(1+t^2/2)/v_{\rm turn})$。程序按地球半径 $R$ 和实际 FFT 频率（Hz）计算 $K$，半径用 km 时慢度用 s/km。这里利用高阶近似 $\sqrt{\lambda_\ell}\simeq\ell+1/2$。倏逝波在 $K$ 以上仍可能有贡献。

在零频处，式（30）的积分在相邻子层相加，内部界面的对数项相消。点源径向衰减的主因子为 $\exp(-c\,a_j)$。半径为 $a$ 的圆盘源通过式（44）引入角尺度 $a/r_s$。初估时取两种尺度中较大者。

$$
\sum_i c\ln\frac{r_{i,\rm hi}}{r_{i,\rm lo}}
=c\left|\ln\frac{r_s}{r_j}\right|=c\,a_j,\qquad b_j=\max(a_j,a/r_s).\tag{31c}
$$

由 $c\simeq\ell$ 取六个衰减尺度，得到试算值 $6/b_j$。程序对初值限幅以控制开销。圆盘源系数未必按指数衰减，因此用圆盘角尺度只作平滑程度的经验估计。

$$
H_j=\begin{cases}
\max(48,\min(2500,\lceil6/b_j\rceil)),&b_j>0,\\
2500,&b_j=0,
\end{cases}\qquad H=\max_j H_j .\tag{31d}
$$

2500 只限制自动估算的低频初值。若 `min_harmonic` 为正，则沿用原搜索，从 12 度起逐度检验 $c\,a_j>A_*$，搜索到指定值为止。如果均未通过，取指定值加 1。指定值小于 12 时直接取 12。该参数规定搜索范围，实际截断度可能高于或低于它。

#### 用两个截断度估计频谱变化

设当前最高球谐度为 $n$。式（32）的六个源列对应 $m=(0,0,0,1,1,2)$。把式（33）的各条复谱乘以式（44）或第 11.1 节中的 $D_\ell$，点源乘以 1，得到 $u_\ell$。检验只用副本，存盘的径向谱不依赖台站坐标和输出选择。

同深度点源的谱可能随球谐度增大。取 $L=n$，按式（39h3）拟合参考谱 $b_\ell$。未通过拟合检验、源检半径不同或使用非零源窗时，取 $b_\ell=0$。预留一个高阶相邻项，对残差用两个截断度加窗求和。

$$
v_\ell=u_\ell-b_\ell,\qquad N=n-1,\quad
M=\lfloor0.9N\rfloor,\quad k_t=\lfloor4t/5\rfloor .\tag{31e}
$$

$$
W_t(\ell)=\begin{cases}
1,&\ell\le k_t,\\
\cos^2\!\left(\dfrac{\pi(\ell-k_t)}{2(1+t-k_t)}\right),&k_t<\ell\le t,\\
0,&\ell>t .
\end{cases}\tag{31f}
$$

令 $S_t=\sum_{\ell=m}^N W_t(\ell)v_\ell P_\ell^m(x)$，对 $|S_N-S_M|^2$ 积分时，正交性使交叉项消失。根据式（A8），球面梯度使模方增加一个 $\lambda_\ell$ 因子。再乘一次可估计二阶导数对高阶谱的敏感程度。

$$
\frac12\int_{-1}^1 P_\ell^m P_k^m\,dx
=\delta_{\ell k}\frac{(\ell+m)!}{(2\ell+1)(\ell-m)!},\qquad
w_{\ell h}=\frac{(\ell+m)!\,\lambda_\ell^h}{(2\ell+1)(\ell-m)!} .\tag{31g}
$$

将变化量的模方 $B$ 除以原谱加窗后的功率 $A$。分母为零或小到可能下溢时跳过该项。包括零度在内，均取 $\lambda_\ell^0=1$。当 $h=0$ 时，分子是测度 $dx/2$ 下两窗之差的 $L_2$ 范数平方。

$$
\begin{aligned}
B&=\sum_{\ell=m}^N w_{\ell h}|v_\ell|^2[W_N(\ell)-W_M(\ell)]^2,\\
A&=\sum_{\ell=m}^N w_{\ell h}|u_\ell|^2 W_N(\ell)^2 .
\end{aligned}\tag{31h}
$$

位移组 $(U,V,W)$ 分别取 $h=(0,1,1)$，梯度组 $(U,V,W,E,F,G)$ 取 $(1,2,2,0,1,1)$，重力组 $(P,Q)$ 取 $(1,0)$。这些幂次包括矢量球谐基中已有的切向导数。

#### 自适应扩展与停止条件

加窗会掩盖外推偏差。对同深度点源，再检验拟合区间以上直至 $N$ 的未加窗残差。即使拟合时只选取部分样本，这里仍逐度检查。

$$
T=\sum_{\ell=\lfloor0.85n\rfloor+1}^N w_{\ell h}|v_\ell|^2,\quad
\epsilon_{j,m,u,h}^2=\frac{1}{A}
\begin{cases}
\max(B,T),& r_j=r_s,\ a=0,\\
B,&\text{otherwise}.
\end{cases}\tag{31h1}
$$

对同深度点源，在每个源列内合并重力项。切向加速度由 $P$ 的球面梯度除以 $r_j$ 得到，径向分量用 $Q$。两者正交。先对 $X=A,B,T$ 分别取 $X_g=X_{P,1}/r_j^2+X_{Q,0}$，使两项量纲一致，再按式（31h1）取最大值。其他分量仍分别检验。

若 `harmonic_tolerance` $\tau$ 为正，要求每个接收深度的各组均通过检验。

$$
\epsilon(f,n)=\max_j\max_{g}\max_{(m,u,h)\in g}\epsilon_{j,m,u,h}
\le \tau .\tag{31i}
$$

#### 为什么检验残差

若将式（38a）的差分变换连续作用两次，实际检验的场会乘上 $(1-\cos\Delta)^2$。该权重在近源处为 $\Delta^4/4+O(\Delta^6)$，因此在范数平方中，应力变化最剧烈的近源区域所占权重很小。对高阶谱进行两次递推还可能使数值接近的复数相减。式（31h）和（31h1）直接检验减去拟合奇异项后的谱，在检验前不作角向差分。

这一指标估计截断度变化对频谱的影响。式（39h）则单独检验参考谱对已计算高阶谱的预测能力。两者都不需要给定台站的角距离。因此，合成时限制慢度带可以与全波场共用径向谱，但第 10 节的合成方法有所不同。

#### 球谐度预算

正的 `max_harmonic` 直接规定硬上限 $C$。输入 0 时，使用转向点滤波前的传播项 $K_s=\lceil 2\pi R f_c p_s\rceil$，并为倏逝尾项预留空间。由 $\exp(-n b)=\exp(-12)\tau^2$ 解出 $n$，可得留有余量的经验尺度。对 $b$ 设下限，使半径接近时的预算仍为有限值。

$$
C_{\rm auto}=K_s+
\begin{cases}
\displaystyle\max\!\left(H,\max_j\left\lceil
\frac{12+2\ln(1/\tau)}{\max(b_j,10^{-3})}\right\rceil\right),&\tau>0,\\
H,&\tau=0 .
\end{cases}\tag{31j}
$$

#### 选择下一次试算的球谐度

当 $\tau>0$ 时，记上一频率通过检验的截断度为 $n_-$，首个频率或上一频率未满足容差时取零。当前频率的各组仍须重新检验。记 $e_i=\epsilon(f,n_i)$，最大步长为 $U_i=\max(32,\lceil n_i/2\rceil)$。

若 $e_{i-1}>e_i>\tau$，将 $\log e$ 线性外推至 $\log\tau$，再增加 5% 余量。首次试算若有 $n_->0$ 且 $e_0>\tau$，则取 $d_0=0.08n_0\log(e_0/\tau)$。其余情况直接取 $s_i=U_i$。其中 $\epsilon_{\rm mach}$ 是机器精度。

$$
\begin{aligned}
n_0&=\min\{C,\max(48,H+K(f),\lfloor0.98n_-\rfloor)\},\\
d_i&=\frac{1.05(n_i-n_{i-1})\log(e_i/\tau)}
{\max(\epsilon_{\rm mach},\log(e_{i-1}/e_i))},\\
s_i&=\min\{U_i,\max(32,\lceil n_i/25\rceil,\lceil d_i\rceil)\},\\
n_{i+1}&=\min\{C,n_i+s_i\}.
\end{aligned}\tag{31k}
$$

只有尚未达到上限且路径滤波未提前截断时，才继续试算。复用已有的单位跳量解，按新范围更新辅助表，仅对新增球谐度求解整批接收深度。在辐射边界按需计算汉克尔函数比值。

若 $\tau=0$ 且有自动参数，取 $\min(C,H+K(f))$，跳过检验。若三个参数都为正且 $\tau=0$，仍用式（31）。路径滤波可进一步减小截断度。若 $N<8$，或同深度点源的 $n<48$，检验的三组指标均取 1。

自动估算或自适应截断时，若指定的正上限 $C<K_s$，程序对该源提示 `WARNING: degree limit below estimated band`。当 $\tau>0$ 时，若无法继续扩展且式（31i）未通过，或未启用最小转向深度过滤（`lylwa=0`）且 $C<K(f)$，程序提示 `WARNING: harmonic tolerance unmet`，仍写入该频率的谱。后一种情况下，即使两窗检验通过也会警告。逐频率判断只要求覆盖 $K(f)$，因此 $C<H+K(f)$ 时仍可能通过。此时应提高上限复算，对比带符号的波形，尤其要核对最近接收点的应力。两窗差异小并不能约束未计算的尾项，也不能保证辐射节点附近单个分量的相对误差。

对同深度点源，$A$ 本身可能随 $n$ 增大。应独立检验小震中距的结果。容差限制的是相对频谱指标，不能保证带符号的应力误差随 $n$ 增大而减小。第 10 节在合成时选择差分阶数，不改变已存储的球谐度。

对同深度点源，在非零震中距处分别改变球谐度上限、相对容差和径向衰减阈值，比较带符号波形。通过日志核实实际参与求和的球谐度。若两次计算实际截断度相同，结果一致仍不能证明收敛。在介质连续处，还可固定非零震中距，从两侧逐步接近目标深度，检验所得极限。

(qssp-sum)=
## 球谐求和与应力恢复

### 8  单位跳量到格林频谱

引入列选择向量 $e_i$。给球型单位跳量解右乘源列 $b$，给环型解右乘 $d$。令 $s_\ell=(2\ell+1)/(4\pi r_s^2)$，来自球面点源展开与面积元 $r_s^2d\Omega$，并置 $a_s=(\tilde v_{S,s}/\tilde v_{P,s})^2$。

球对称模型中，力投影产生牵引跳量，矩张量的径向导数产生位移跳量，切向导数投影到球面梯度后除以其范数平方 $L$。代入径向本构关系，按 `qpgrnspec.f` 中六个源通道的归一化得到

$$
\begin{aligned}b_1&=-s_\ell e_2,\quad d_1=d_2=d_3=0,\\b_2&=s_\ell[e_1/K_s-(4a_s/r_s)e_2+(2a_s/r_s)e_4],\\b_3&=s_\ell[e_1/K_s+(3-4a_s)(e_2-e_4/2)/r_s],\\b_4&=-s_\ell e_4/L,\quad d_4=-s_\ell e_2/L,\\b_5&=s_\ell e_3/(L\mu_s),\quad d_5=s_\ell e_1/(L\mu_s),\\b_6&=-s_\ell e_4/(Lr_s),\quad d_6=s_\ell e_2/(Lr_s).\end{aligned}\tag{32}
$$

这里 $K_s=\rho_s\tilde v_{P,s}^2$、$\mu_s=\rho_s\tilde v_{S,s}^2$。顺序为径向力、爆炸、轴对称偏量、水平力、倾滑、走滑。第 4 和 5 项要求 $\ell\ge1$，第 6 项要求 $\ell\ge2$。剪切源表达式只适用于固体。

$$
\begin{aligned}(U,E,V,F,\Phi,X)^T&=\mathcal Y_j b_i,\qquad (W,G)^T=\mathcal Y_{T,j}d_i,\\P&=\Phi,\qquad Q=X+4\pi G_N\rho_{\rm above}U-(\ell+1)\Phi/r_j.\end{aligned}\tag{33}
$$

在最外界面令上覆密度为零。八份顺序二进制文件依次保存 U、V、W、E、F、G、P、Q。W、G 各三列，其余各六列，每个频率与球谐度共 42 个双精度复数。

### 9  六基源与球谐求和

在震源处用径向、向南、向东为 $r,\theta,\phi$ 轴。台站方位 $a$ 从南向东量。令 $M$ 为对称矩张量，$F$ 为单力，写出各谐波阶数的投影。

$$
e=\operatorname{tr}(M)/3,\quad c=M_{rr}-e,\quad d=(M_{\theta\theta}-M_{\phi\phi})/2,\quad h=M_{\theta\phi}.\tag{34}
$$

$$
\begin{aligned}(w_1,w_2,w_3)&=(F_r,e,c),\\w_4&=F_\theta\cos a+F_\phi\sin a,\quad w_7=F_\theta\sin a-F_\phi\cos a,\\w_5&=M_{r\theta}\cos a+M_{r\phi}\sin a,\\w_8&=M_{r\theta}\sin a-M_{r\phi}\cos a,\\w_6&=h\sin2a+d\cos2a,\qquad w_9=h\cos2a-d\sin2a.\end{aligned}\tag{35}
$$

逐个代入六个单位张量即得 `qpwvint.f` 的六列权重。前三个通道对应 $m=0$，第 4、5 个对应 $m=1$，第 6 个对应 $m=2$。横向分量对后三个通道使用 $w_7,w_8,w_9$。非对角单位源的两个对称元素均为 1，合成时无需再乘 2。

给定震中角 $\Delta$，令 $x=\cos\Delta$。`legendre.f` 不带 Condon–Shortley 相位，缓存去掉 $\sin^m\Delta$ 的缔合勒让德函数。由于 $P_\ell^m=(1-x^2)^{m/2}d^mP_\ell/dx^m$，对勒让德递推式求导得

$$
H_m^m=(2m-1)!!,\quad H_{m+1}^m=(2m+1)xH_m^m,\quad H_\ell^m=\frac{(2\ell-1)xH_{\ell-1}^m-(\ell+m-1)H_{\ell-2}^m}{\ell-m}.\tag{36}
$$

$$
 u_r(\Delta)=\sum_{\ell}\sum_{i=1}^6 w_i U_{\ell i}\,H_\ell^{m_i}(x)\sin^{m_i}\Delta .\tag{37}
$$

上式显示未加窗的径向合成。切向分量对同一谐波取角导数及旋梯度。每对震源与台站的多项式与频率无关，因而六基源和各频率可共用。

#### 小震中角的计算

设震源和接收点的纬度为 $\varphi_s,\varphi_r$，经度差为 $q=\lambda_r-\lambda_s$。`disazi.f` 将接收点的单位径向矢量投影到震源处的北、东和径向基上。利用 $1-\cos q=2\sin^2(q/2)$ 得到

$$
\begin{aligned}N&=\sin(\varphi_r-\varphi_s)+2\sin\varphi_s\cos\varphi_r\sin^2(q/2),\\ E&=\cos\varphi_r\sin q,\qquad C=\sin\varphi_s\sin\varphi_r+\cos\varphi_s\cos\varphi_r\cos q,\\ \Delta&=\operatorname{atan2}\!\left(\sqrt{N^2+E^2},C\right).\end{aligned}\tag{37a}
$$

即使 $C$ 舍入为 1，前两个投影仍能保留小角距信息。设 $s=\sin\Delta$，$L=\ell(\ell+1)$，$A=P_\ell'(x)$，$B=P_\ell''(x)$，$Y_m=s^m H_\ell^m(x)$。对勒让德方程求导得到 $s^2 B'=4xB-(L-2)A$，于是

$$
\begin{aligned}Y_1&=sA,&\quad\partial_\Delta Y_1&=xA-s^2B,\\ Y_2&=s^2B,&\quad s^{-1}\partial_\Delta Y_2&=(L-2)A-2xB,\\ A(1)&=L/2,&\quad B(1)&=L(L-2)/8.\end{aligned}\tag{37b}
$$

在勒让德方程及其导数中令 $x=1$，即可得到 $A(1)$ 和 $B(1)$。轴线上直接计算合并后的表达式，避免除以 $s$。

### 10  空间滤波及应力恢复

固定阶数 $m$，记 $S=\sum_{\ell=m}^\infty a_\ell P_\ell^m(x)$，并令 $\ell<m$ 时 $a_\ell=0$。根据 Wang 与 Wang（2007）式（16）至（20），将级数乘以 $1-x$，等价于对球谐系数做一次如下的差分变换。

$$
(\mathcal D_m a)_\ell=a_\ell-\frac{\ell+m+1}{2\ell+3}a_{\ell+1}-\frac{\ell-m}{2\ell-1}a_{\ell-1}.\tag{38}
$$

由三项递推展开 $xP_\ell^m$，再按相同球谐度合并各项，得到

$$
\begin{aligned}(2\ell+1)xP_\ell^m&=(\ell+m)P_{\ell-1}^m+(\ell-m+1)P_{\ell+1}^m,\\ (1-x)S&=\sum_{\ell=m}^{\infty}(\mathcal D_m a)_\ell P_\ell^m(x).\end{aligned}\tag{38a}
$$

按 Wang 等（2017）第 3.3 节式（32）至（34）的记号，$F=a$，$G=\mathcal D_m F$。该文式（34）第二行中 $F_{\ell-1}$ 项的分母印为 $2\ell-3$。在式（38a）首行将 $\ell$ 换为 $\ell-1$，可知分母应为 $2\ell-1$，与 2007 年论文式（19）及 `qpwvint.f` 一致。取 $m=0$、$F_0=1$，其余系数为零。由 $(1-x)P_0=P_0-P_1$ 得 $G_1=-1$，按误印的分母则得到 $+1$。

固定 $m$，当 $\ell$ 增大时，两侧邻项的权重均趋于 $1/2$。因此一次变换的主项为中心二阶差分乘以 $-1/2$。连续施加两次同一算子，得到二阶变换。

$$
(\mathcal D_m a)_\ell\simeq-\tfrac12(a_{\ell+1}-2a_\ell+a_{\ell-1}),\qquad \mathcal D_m^2 a=\mathcal D_m(\mathcal D_m a).\tag{38b}
$$

当震源与接收点深度接近时，幅值大、随球谐度缓慢变化的近场谱背景可能掩盖远场的振荡谱。在球谐度域做差分能压低这个背景，使远场振荡在数值上相对更显著，并可减少截断引起的伪震相。引入窗权重 $t_{\ell,d}$ 后，求和式为

$$
S_d(x)=\frac{\sum_\ell t_{\ell,d}(\mathcal D_m^d a)_\ell P_\ell^m(x)}{[2\sin^2(\Delta/2)]^d},\qquad d\in\{0,1,2\}.\tag{39}
$$

当 $\Delta>0$ 时，对不加窗且边界项齐全的完整级数除回几何因子 $(1-x)^d$ 即恢复 $S$，物理近场也随之恢复。震中距趋近于零时，反除将残余误差放大约 $(2/\Delta^2)^d$ 倍。零距采用直接求和。

有限频带下，差分把系数移至窗权重不同的相邻度，求和上限也可能随 $d$ 变化。各阶加窗和可能不同，直接切换便可能引起跳变。

(qssp-kummer)=

#### Kummer 参考谱分离与残差求和

选取具有已知解析和 $R_m$ 的参考谱 $b_\ell$，使其描述 $a_\ell$ 中的缓变背景。先减去参考谱，再对残差应用式（38a），最后补回参考场。当 $\Delta>0$ 时有

$$
\begin{aligned}R_m(x)&=\sum_{\ell=m}^{\infty}b_\ell P_\ell^m(x),\qquad e_\ell=a_\ell-b_\ell,\\S(x)&=R_m(x)+\frac{1}{(1-x)^d}\sum_{\ell=m}^{\infty}(\mathcal D_m^d e)_\ell P_\ell^m(x).\end{aligned}\tag{39a}
$$

Wang 与 Wang（2007）式（3）用 Hankel 积分说明这一分离思路。该文式（24）至（27）讨论静态地表点质量载荷，从负荷 Love 数 $h_n$ 和 $n l_n$ 中分别减去高阶极限 $h_\infty$ 和 $l_\infty$，再解析补回相应的场。第 4.3 节和第 5 节讨论了近源处与差分变换的结合。动态矩张量源需根据各自的谱确定参考项。

启用 Kummer 修正时，QSSP2027 在每个频率下，对每个源通道的各径向谱 $U,V,W,E,F,G,P,Q$ 分别拟合参考项。本节局部记号 $L=\ell_f$ 表示该频率的最高可用球谐度，$s=\sin\Delta$，$q=1-x=2\sin^2(\Delta/2)$。按源通道取 $m=0,1,2$。

$$
\ell\ge m,\qquad b_\ell=z^\ell\frac{\ell!}{(\ell+m)!}\sum_{k=0}^{p}c_k\left(\frac{\ell}{L}-1\right)^k,\qquad z=\frac{\min(r_s,r_j)}{\max(r_s,r_j)}.\tag{39b}
$$

为解析求和，将 $X^\ell$ 按 $e^{\mathrm i\psi}$ 的幂展开，取 $m$ 阶傅里叶系数。与式（36）相位约定下的 Rodrigues 公式比较，得到

$$
[e^{\mathrm i m\psi}]\,X^\ell=\mathrm i^m\frac{\ell!}{(\ell+m)!}P_\ell^m(x),\qquad X=x+\mathrm i s\cos\psi.\tag{39c}
$$

当 $0<z<1$ 时，对 $z^\ell X^\ell$ 求和得 $(1-zX)^{-1}$。其傅里叶系数满足

$$
(1-zx)C_n-\frac{\mathrm i zs}{2}(C_{n-1}+C_{n+1})=\delta_{n0}.
$$

衰减解为 $C_n=(\mathrm i zs/B)^{|n|}/\sqrt H$。将 $C_m$ 除以 $\mathrm i^m$ 得

$$
\begin{aligned}H&=(1-z)^2+2zq,\qquad B=(1-z)+zq+\sqrt H,\\ \sum_{\ell=m}^{\infty}z^\ell\frac{\ell!}{(\ell+m)!}P_\ell^m(x)&=s^m\mathcal G,\qquad\mathcal G=\frac{(z/B)^m}{\sqrt H}.\end{aligned}\tag{39d}
$$

算子 $z\partial_z$ 使每项乘以 $\ell$。也可以引入辅助变量 $t$，将函数展开并提取 $t^k$ 的系数，记为 $[t^k]$。

$$
R_m=\sum_{k=0}^p c_k\left(\frac{z\partial_z}{L}-1\right)^k(s^m\mathcal G)=s^m\sum_{k=0}^p c_k\, k!\,[t^k]\!\left(e^{-t}\mathcal G(ze^{t/L},x)\right).\tag{39e}
$$

若 $z=1$ 且 $\Delta>0$，取 $z\to1^-$ 时的 Abel 极限。$z=x=1$ 对应点源重合奇点。式（39e）的解析参考场包含全部球谐度，给残差加窗与给原谱直接加窗的结果一般不同。

#### 参考场的角导数

固定 $z$，有 $H_x=-2z$ 和 $B_x=-z(1+1/\sqrt H)$。先求 $\mathcal G$ 的对数导数，再对一阶导数求导，得到

$$
\begin{aligned}u&=\frac{z(1+1/\sqrt H)}{B},\qquad A=\frac zH+mu,\qquad \mathcal G_x=A\mathcal G,\\\mathcal G_{xx}&=\mathcal G\left[A^2+2\left(\frac zH\right)^2+m\left(u^2+\frac{z^2}{BH^{3/2}}\right)\right].\end{aligned}\tag{39f}
$$

对 $\theta=\Delta$ 使用 $\partial_\theta=-s\partial_x$。按式（35）提出方位权重，记 $(\kappa_0,\kappa_1,\kappa_2)=(0,-1,2)$。在单位球面的正交归一基下，由 $H_{\phi\phi}=x y_\theta/s-m^2y/s^2$ 和 $H_{\theta\phi}=\partial_\theta y_\phi$ 求表面梯度与协变 Hessian 矩阵。先合并 $s$ 的幂次，得到

$$
\begin{aligned}y&=s^m\mathcal G,\qquad y_\theta=mxs^{m-1}\mathcal G-s^{m+1}\mathcal G_x,\\y_\phi&=\kappa_m s^{m-1}\mathcal G,\\H_{\theta\theta}&=m(m-1)s^{m-2}\mathcal G+s^m[-m^2\mathcal G-(2m+1)x\mathcal G_x+s^2\mathcal G_{xx}],\\H_{\phi\phi}&=-m(m-1)s^{m-2}\mathcal G-s^m(m\mathcal G+x\mathcal G_x),\\H_{\theta\phi}&=\kappa_m[(m-1)xs^{m-2}\mathcal G-s^m\mathcal G_x].\end{aligned}\tag{39g}
$$

在轴线上先省去系数为零的项，再计算 $s$ 的幂。$y,y_\theta,y_\phi,H_{\theta\theta},H_{\phi\phi},H_{\theta\phi}$ 依次对应直接求和中的 `y`、`dy`、`qy`、`htt`、`hpp` 和 `htp`。对每一度，负迹 $-H_{\theta\theta}-H_{\phi\phi}$ 给出 $\ell(\ell+1)y$。对这些核分别按式（39e）提取系数，只需对残差做数值求和。

#### 参考谱拟合与检验

源检半径不同时，点源全波计算在 $L\ge48$ 且 $3\le-L\log z\le24$ 时尝试式（39b）。对 $\lfloor0.60L\rfloor$ 至 $\lfloor0.85L\rfloor$ 的球谐度做 QR 拟合，执行两遍正交化。按 $p=0,1,2,3$ 的顺序试算，暂存首个在未参与拟合的尾段 $J$ 上满足下式的候选模型。

$$
\frac{\|a-b\|_{2,\,J}^2}{\|a\|_{2,\,J}^2}\le 10^{-5},\qquad J=\{\lfloor0.85L\rfloor+1,\ldots,L\}.\tag{39h}
$$

相对 $L_2$ 容限约为 $0.316\%$。继续试算至三次。仅当更高次模型在 $J$ 上的相对 $L_2$ 误差降至当前候选值的十分之一或更低（误差平方之比不超过 $0.01$）时，才替换候选模型。若已保留模型的相对误差平方不超过 $10^{-20}$，则提前结束。尾段能量 $\sum_{\ell\in J}|a_\ell|^2$ 低于全谱能量的 $10^{-24}$ 时跳过拟合。采用非零源窗或限制慢度带时不做 Kummer 修正。对未通过检验的谱取 $b=0$。此检验只衡量已计算频带内的拟合效果，不能给出未计算尾项的误差上界。

(qssp-abel)=

#### 同深度点源与 Abel 极限

当 $r_j=r_s$ 时，式（39b）中的 $z^\ell$ 恒等于 1。源列及角导数可能不再随球谐度增大而衰减。以式（32）中产生 $2\ell+1$ 因子的球面狄拉克分布展开为例。在源坐标系赤道上，$P_{2k}(0)=(-1)^k\binom{2k}{k}4^{-k}\sim(-1)^k/\sqrt{\pi k}$。因此 $(2\ell+1)P_\ell(0)$ 的偶数项绝对值反而增大。不断提高普通级数的截断度无法恢复该项在源外的取值。

为分离奇异项，先将参考级数各项乘以收敛因子 $\rho^\ell$，其中 $0<\rho<1$。对固定的 $q>0$，在式（39d）中令 $\rho\uparrow1$，则 $H\to2q$，$B\to q+\sqrt{2q}$。记 $w=\sin(\Delta/2)$，得到

$$
\lim_{\rho\uparrow1} s^m\mathcal G(\rho,x)
=\frac{1}{2w}\left(\frac{\cos(\Delta/2)}{1+w}\right)^m .\tag{39h1}
$$

式（39e）中表示球谐度幂次的微分算子必须先作用于生成函数，再取极限。对固定的 $q>0$，生成函数在 $\rho=1$ 邻域解析，因此各有限阶导数均具有相应的单侧极限。取 $m=0$，对 $H=1-2\rho x+\rho^2$ 求导，得到一项可独立检验的恒等式。

$$
\begin{aligned}
\sum_{\ell=0}^\infty(2\ell+1)\rho^\ell P_\ell(x)
&=(2\rho\partial_\rho+1)H^{-1/2}\\
&=\frac{1-\rho^2}{H^{3/2}}\ \longrightarrow\ 0
\quad (\Delta>0).
\end{aligned}\tag{39h2}
$$

该极限在源外为零，与集中于震源的狄拉克分布一致。若 $x=1$，右端等于 $(1+\rho)/(1-\rho)^2$，随 $\rho\uparrow1$ 发散。有限球谐度、选取源面的一侧或 Abel 延拓都不能赋予点源重合处有限的物理取值。

下文的幂次选择可用局部尺度分析说明。当水平波数 $k\simeq(\ell+1/2)/r_s$ 很大时，以 $\zeta$ 表示局部法向坐标。由连续性及导数跳量，标量方程 $(\partial_\zeta^2-k^2)G=-\delta(\zeta)$ 的衰减解是 $G=e^{-k|\zeta|}/(2k)$。在 $\zeta=0$ 处，$1/k$ 与震源因子 $2\ell+1$ 的主阶相消。一次空间微分可再引入一个 $k$ 因子。因此力源位移从常数项开始试拟合，矩张量源或梯度各增加一幂。此分析给出候选幂次，分层弹性介质中的具体分量仍可能出现主项抵消。

若全波场中存在点源与接收点完全重合的源台对，程序对它们单独用原始有限带加窗求和，并给出警告。同深度参考谱只用于非零震中距。检验收敛性或对物理场插值时，应排除完全重合的节点。

#### 同深度参考谱的求和

对源检同深度、震中距非零的点源全波场，若 $L\ge48$，QSSP2027 单独构造参考谱。令 $\beta_{\ell m}=\ell!/(\ell+m)!$，$y_\ell=(\ell+1/2)/L$。拟合和试算指标均直接计算 $y_\ell$ 的各次幂。仅在合成时才使用式（39h4）的指数展开。

$$
b_\ell^{\rm fit}=\beta_{\ell m}\sum_{p=-3}^{p_*} c_p y_\ell^p,\qquad
\begin{array}{c|rrrrrrrr}
 &U&V&W&E&F&G&P&Q\\\hline
p_*\text{ (force)} &0&-1&-1&1&0&0&-1&0\\
p_*\text{ (moment)} &1&0&0&2&1&1&0&1
\end{array}\tag{39h3}
$$

式（32）中的第 1、4 列为力源。矩张量源相对力源多一次空间微分，因此最高幂次增加 1。求梯度也会增加一个球谐度因子。水平势 $V,W$ 在合成时还需取角导数，表中列出的是取角导数前的幂次。

在伽马积分中令 $u=t y_\ell$，得到负幂项的拉普拉斯积分。以 $t_0^*=0$ 和 $t_j^*=64\cdot2^{j-25}$（$1\le j\le 25$）为端点划分 25 段，每段使用八点高斯–勒让德求积。记节点和权重为 $t_i,\omega_i$。

$$
\begin{aligned}
y_\ell^{-k}&=\frac{1}{(k-1)!}\int_0^\infty t^{k-1}e^{-t y_\ell}\,dt,
\qquad z_i=e^{-t_i/L},\\
\sum_{k=1}^3 c_{-k}y_\ell^{-k}&\simeq\sum_i d_i z_i^\ell,
\qquad d_i=\omega_i e^{-t_i/(2L)}\sum_{k=1}^3\frac{c_{-k}t_i^{k-1}}{(k-1)!}.
\end{aligned}\tag{39h4}
$$

由分部积分可得，积分上限截在 64 时，省略部分占总积分的比例为 $e^{-64y_\ell}\sum_{j=0}^{k-1}(64y_\ell)^j/j!$。当 $y_\ell=0.6$ 且 $1\le k\le3$ 时，这一比例小于 $2\times10^{-14}$。该估计不包括 $[0,64]$ 内的求积误差。

令 $F_m(\rho,x)=s^m\mathcal G(\rho,x)$，见式（39d）。由此得到的 200 个指数项及多项式项均可解析求和。非负幂项先求导再按式（39h1）取极限，其他项在各 $z_i<1$ 处使用式（39d）。

$$
R_m(x)=\lim_{\rho\uparrow1}\sum_{p=0}^{p_*} c_p
\left(\frac{\rho\partial_\rho+1/2}{L}\right)^p F_m(\rho,x)
+\sum_i d_i F_m(z_i,x).\tag{39h5}
$$

若 $p_*<0$，第一项为空和。减去和补回参考谱时使用相同的求积节点和权重。即便低阶处的积分近似较差，有限求积仍使参考谱有界，低阶谱与参考谱之差保留在残差中。角导数由式（39f）和（39g）给出。

同深度拟合从 $\lfloor0.60L\rfloor$ 开始，每隔 $1+\lfloor L/512\rfloor$ 度取样，直至 $L$。将谱除以 $\beta_{\ell m}$，用不超过 $\lfloor0.85L\rfloor$ 的样本拟合，余下的样本用于检验。从 $p_*$ 起逐次加入较低幂直至 $-3$，用两遍正交化的 QR 分解求解，并对缩放后的样本使用式（39h）。新模型的误差平方低于上次接受值的四分之一时才替换。若投影后新列的范数不超过 $10^{-12}$ 或已接受模型的相对误差平方小于 $10^{-20}$，则提前停止。检验段信号能量为零或低于浮点数的有效范围，或所有拟合都未通过时，保留原谱。

#### 自适应选择差分阶数

在每个频率下，分别估计位移、梯度和重力对截断的敏感性。由 $P_\ell^m$ 在测度 $dx/2$ 下的正交性，$h=0$ 时得到下列 Parseval 范数。估算导数的贡献时，每阶导数增加一个因子 $\ell(\ell+1)$。当 $h=0$ 时，幂因子恒取 1。

$$
\|v\|_{m,h}^2=\sum_{\ell=m}^{M_0}\frac{(\ell+m)!}{(2\ell+1)(\ell-m)!}[\ell(\ell+1)]^h\,|v_\ell|^2.\tag{39i}
$$

位移组 $(U,V,W)$ 取 $h=(0,1,1)$，梯度组 $(U,V,W,E,F,G)$ 取 $(1,2,2,0,1,1)$，重力组 $(P,Q)$ 取 $(1,0)$。每组 $\mathcal C$ 内所有源通道共用选阶结果。对每条残差谱 $e=a-b$ 用式（38）变换，比较两个嵌套球谐度窗。略去范数为零的项。

$$
\eta_d=\max\!\left(\eta_*,\sqrt{\sum_{a\in\mathcal C}\frac{\|(t_d-t_d^\prime)\mathcal D_m^d e\|_{m,h}^{\,2}}{\|e\|_{m,h}^{\,2}}}\right),\qquad \eta_*=64\,\epsilon_{64}.\tag{39j}
$$

当 $L\ge12$ 时，全波计算中各阶外窗 $t_d$ 的上限为 $M_d=L-1-d$，内窗 $t_d^\prime$ 的上限为 $\lfloor0.9M_d\rfloor$。两窗的低端相同，各自上限乘以 $0.8$ 后向下取整，作为高端衰减起点。分母采用 $m$ 至 $M_0=L-1$ 的未加窗残差。指定慢度带、$L<12$ 或 $\eta_0=\eta_*$ 时只取 $d=0$。

当 $q>0$ 时，以相同的尺度 $E_d$ 估计不相关误差和同向偏差，按下式求非负权重。这是保守的数值估计，不能保证真实误差的上界。

$$
\underset{\beta_d\ge 0,\;\sum_d\beta_d=1}{\operatorname{minimize}}\quad\sum_{d=0}^2(E_d\beta_d)^2+\left(\sum_{d=0}^2 E_d\beta_d\right)^2,\qquad E_d=\frac{\eta_d}{q^d}.\tag{39k}
$$

令 $r_d=q^d/\eta_d$、$T=\sum E_d\beta_d$。由 KKT 条件，正权阶满足 $E_d^2\beta_d+E_dT=\lambda$，其中 $\lambda$ 是公共乘子。零权阶满足 $E_dT\ge\lambda$。代入 $\tau=T/\lambda$ 并归一化，得到

$$
\begin{aligned}\tau&=\frac{\sum_{d\in\mathcal A}r_d}{1+|\mathcal A|},\qquad \mathcal A=\{d:r_d>\tau\},\\ \beta_d&=\frac{r_d(r_d-\tau)_+}{Z},\qquad Z=\sum_i r_i(r_i-\tau)_+.\end{aligned}\tag{39l}
$$

初始令 $\tau=0$，按 $r_d$ 从大到小依次检查。若 $r_d>\tau$，则把该阶加入集合并用式（39l）更新 $\tau$，否则停止。令 $N_d$ 为式（39）应用于残差时的分子。将式（39l）代入 $R_m+\sum_d\beta_d N_d/q^d$，先约去 $q^d$ 再计算。

$$
\widehat S=R_m+\sum_{d=0}^2\frac{(r_d-\tau)_+}{\eta_d Z}\,N_d,\qquad (v)_+=\max(v,0).\tag{39m}
$$

当 $q=0$ 时只有 $r_0$ 为正。许多距离只需一个阶次。主导阶对应最大的 $r_d$。频谱固定时，参与计算的阶次集合发生变化，权重仍连续，但导数可能跳变。

#### 应力恢复与坐标旋转

令 $D_{ij}=(\nabla{\bf u})_{ij}$，行是位移方向，列是求导方向。对球坐标基向量一并求导，用第二节牵引关系取径向导数，得到

$$
D=\begin{pmatrix}u_{r,r}&(u_{r,\theta}-u_\theta)/r&(u_{r,\phi}/\sin\theta-u_\phi)/r\\u_{\theta,r}&(u_{\theta,\theta}+u_r)/r&(u_{\theta,\phi}/\sin\theta-u_\phi\cot\theta)/r\\u_{\phi,r}&u_{\phi,\theta}/r&(u_{\phi,\phi}/\sin\theta+u_r+u_\theta\cot\theta)/r\end{pmatrix}.\tag{40}
$$

$$
\epsilon=(D+D^T)/2,\quad {\boldsymbol\Omega}=\tfrac12\nabla\times{\bf u},\qquad \sigma=\lambda_j\operatorname{tr}(\epsilon)I+2\mu_j\epsilon .\tag{41}
$$

令 $b$ 为程序由接收点反方位计算的传播方向角。按 $(\theta,\phi,r)$ 排列后转到东、北、上；张量两侧均须变换。

$$
R_b=\begin{pmatrix}\sin b&\cos b&0\\-\cos b&\sin b&0\\0&0&1\end{pmatrix},\quad u_{\rm ENU}=R_bu,\quad \sigma_{\rm ENU}=R_b\sigma R_b^T .\tag{42}
$$

六分量顺序为 ee、en、ez、nn、nz、zz。应力单位 Pa，剪切应变为张量分量。力学参数取接收层的上端，恰在材料界面处取其下层。

(qssp-axis)=

#### 零震中距处的统一坐标基

近轴时 $a=\operatorname{atan2}(E,-N)$，$b=\operatorname{atan2}(-E',N')$，带撇号的投影由接收点指向震源。$\Delta=0$ 时方位角无定义。经度相同时，完整基与紧凑基都在源端和接收端沿正北方向取极限。

$$
a=b=\pi,\qquad (u_E,u_N,u_U)=(-u_\phi,u_\theta,u_r).\tag{42a}
$$

同在北极或同在南极时，若给定经度不同，须计入经差引起的局部坐标基旋转。若只反转一端的水平基，水平矢量和 $EU,NU$ 剪切分量将反号。由式（37b）和式（40）得到水平位移 $(U_T,U_P)$ 及其梯度的轴上核，以下各项尚未乘方位权重

$$
\begin{aligned}m=1:\quad &U_T=(V+W)A(1),\quad U_P=-U_T,\\ m=2:\quad &D_{\theta\theta}=-D_{\phi\phi}=D_{\theta\phi}=D_{\phi\theta}=\frac{2(V-W)B(1)}{r_j}.\end{aligned}\tag{42b}
$$

对 $U_T$ 用 $w_4,w_5$，对 $U_P$ 用 $w_7,w_8$，对角项用 $w_6$，水平剪切项用 $w_9$。因此 $\Omega_Z=0$。震源与接收点完全重合时，有限阶球谐截断并未消除点源的奇性。

(qssp-synthesis)=
## 源窗、有限断层与独立格林函数

### 11  震源时间函数、重力和逆变换

令 $s=\mathrm i\omega$，$x=(f+\mathrm i f_i)\tau$。将归一化脉冲 $w(t)=2\sin^2(\pi t/\tau)/\tau$ 在 $[0,\tau]$ 积分，展开余弦项为两个指数，并合并三个频率分母，得到 `swavelet.f` 的表达式。

$$
W_0(x)=\int_0^\tau w(t)e^{-st}\,dt=\frac{\mathrm i(e^{-2\pi\mathrm i x}-1)}{2\pi x(1-x^2)},\qquad W_0(0)=1,\quad W_0(1)=-1/2.\tag{43}
$$

波形编号 $p>0$ 使用 Brune 型响应 $W_p=(1+s\tau)^{-p}$。震源相对延迟 $t_s$ 乘 $e^{-s t_s}$，单力时间函数还乘 $s$。有限圆盘源半径 $a$ 则以 $x_a=\cos(a/r_s)$ 计算角谱系数。

$$
D_0=1,\quad D_1=(3+x_a)/4,\qquad D_\ell=\frac{(2\ell-1)x_a D_{\ell-1}+(4-\ell)D_{\ell-2}}{\ell+3}.\tag{44}
$$

重力向量由位势梯度合成。令 $\Gamma$ 为自由空气梯度，$u_z,g_z$ 表示逆变换前的谱通道。重力仪响应还包括垂向运动引起的高度变化与惯性加速度。

$$
\Gamma=-2g/r_j+4\pi G_N\rho_{\rm above},\qquad M_g=(-g_z+\Gamma u_z)/s+s u_z .\tag{45}
$$

若 $A_k$ 已含震源、球谐求和与仪器滤波，`transfs2t.f` 乘折合时间相位 $e^{s_k t_{\rm red}}$，对正频谱补共轭，奈奎斯特点置零。取实部后的内部时序为

$$
v_n=\Delta f\,e^{-2\pi f_i n\Delta t}\operatorname{Re}\sum_{k=0}^{N-1}\tilde A_k\,e^{2\pi\mathrm i kn/N}.\tag{46}
$$

在 $(j+1)d$ 线性插值得 $v_j^*$，末端钳位。程序以 $j=0$ 为首个输出行，三种模式为积分、直接输出和后向差分。

$$
u_j=d\sum_{h=0}^{j-1}v_h^*,\qquad \dot u_j=v_j^*,\qquad \ddot u_j=(v_j^*-v_{j-1}^*)/d,\quad v_{-1}^*=v_0^* .\tag{47}
$$

`time_reduction` 已进频域相位。原生时间列从最早起震时刻开始，Python 读取器按折合时间解释，不应再重复平移。

(qssp-finite)=

#### 11.1  轴对称源窗

在半径 $r_s$ 的震源球面上，令 $\gamma$ 为偏离中心的圆心角，$t=\cos\gamma$。按单位立体角定义核函数，使 $2\pi\int_{-1}^1 K(t)\,dt=1$。将极点旋到源中心，方位积分只保留带谐项。由球谐加法定理，旋回后同一球谐度 $\ell$ 的各阶都乘以同一系数

$$
D_\ell=2\pi\int_{-1}^1 K(t)P_\ell(t)\,dt,\qquad D_0=1.
$$

点源的 $D_\ell=1$。原有的 `DISK` 是弧长半径为 $a$ 的渐消球冠。记 $x=\cos(a/r_s)$，取 $K(t)=3\max(t-x,0)^2/[2\pi(1-x)^3]$。直接积分得 $D_1=(3+x)/4$。将 $(P_\ell-P_{\ell-2})'=(2\ell-1)P_{\ell-1}$ 乘以 $(t-x)^3$，从 $x$ 到 $1$ 分部积分，两端边界项均为零。再代入 $(2\ell-1)tP_{\ell-1}=\ell P_\ell+(\ell-1)P_{\ell-2}$，得到

$$
-3(D_\ell-D_{\ell-2})=\ell D_\ell+(\ell-1)D_{\ell-2}-(2\ell-1)xD_{\ell-1}.
$$

整理即得式（44）。`GAUSSIAN` 以单位点源为初值，求解 $\partial_q K=\Delta_{S_{r_s}}K$。球面拉普拉斯算子的特征值为 $-\ell(\ell+1)/r_s^2$，所以 $D_\ell'(q)=-\ell(\ell+1)D_\ell(q)/r_s^2$，且 $D_\ell(0)=1$。在距离为 $d$ 的局部切平面上，热核 $\exp[-d^2/(4q)]/(4\pi q)$ 沿每个方向的方差为 $2q$。取 $q=a^2/2$，得到球面热核的系数

$$
D_\ell=\exp\!\left[-\frac{\ell(\ell+1)}{2}\left(\frac a{r_s}\right)^2\right].
$$

这里 $a$ 是小角度近似下沿任一切向坐标的标准差。高斯窗没有有限边界。固定球谐度且 $a\to0$ 时，两种窗都趋于点源。`qpalloc.f` 中的 `qp_source_window` 为 `qpgrnspec.f` 中的自适应误差估计和 `qpwvint.f` 中的合成提供同一组系数。误差估计仅作用于副本，合成时对参与求和的谱加窗一次。径向谱存储时未加权，但保留的球谐度范围可能随窗改变。尺寸大于零时关闭同深度点源的尾项修正。

#### 11.2  矩形断层上的破裂

定义走向 $\phi$ 为从北顺时针量取的角度，断层向走向右侧倾斜，倾角为 $\delta$，滑动角 $\lambda$ 从走向朝上倾方向为正。在北、东、下坐标系中，走向、下倾、朝上的法向和滑动方向分别为

$$
\begin{aligned}
\mathbf p&=(\cos\phi,\sin\phi,0),\\
\mathbf b&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf b\times\mathbf p,\qquad
\mathbf l=\cos\lambda\,\mathbf p-\sin\lambda\,\mathbf b .
\end{aligned}
$$

各向同性介质中剪切位错的滑移量为 $D$。由于 $\mathbf l\cdot\mathbf n=0$，$C_{ijkl}D l_k n_l$ 中的各向同性体积项消失，故 $d\mathbf M=\mu D(\mathbf l\otimes\mathbf n+\mathbf n\otimes\mathbf l)dA$。为对应式（32），用 $T(N,E,D)=(-D,-N,E)$ 将 $\mathbf H=T(\mathbf l\otimes\mathbf n+\mathbf n\otimes\mathbf l)T^{\mathsf{T}}$ 写成上、南、东分量。`moments.f` 计算其六个独立分量。对任意线性观测量 $\alpha$，记 $\mathcal G_{\alpha k}$ 为位于 $\mathbf x$ 的单位张量分量 $k$ 经球谐求和后的响应。取 $s=2\pi(-f_i+\mathrm i f)$，含破裂时延的面积积分为

$$
Y_\alpha(s)=\int_A \mu D \,W(s)\,e^{-s(t-t_*)}
\sum_{k=1}^{6} \mathcal G_{\alpha k}(s;\mathbf x)H_k\,dA.
$$

被积函数中的各量均可随位置变化。以顶边起点为原点，矩形长度和宽度为 $L,B$。对 $i=1,\ldots,n_x$、$j=1,\ldots,n_y$，中点求积取 $u=(i-\tfrac12)L/n_x$、$v=(j-\tfrac12)B/n_y$ 和 $\Delta A=LB/(n_xn_y)$。分解 $u\mathbf p+v\mathbf b=(N,E,\Delta z)$，故深度为 $z=z_0+v\sin\delta$。水平偏移 $d=\sqrt{N^2+E^2}$ 通过大圆映射投到参考半径为 $R$ 的球面

$$
\hat{\mathbf r}=\hat{\mathbf r}_0\cos(d/R)
+\frac{N\hat{\mathbf e}_N+E\hat{\mathbf e}_E}{d}\sin(d/R).
$$

右侧三个单位向量取在原点。若 $d=0$，沿用原点。由单位径向量求经纬度。该构造保留断层平面上的面积权重，在各子源的局部地理坐标系中使用相同走向和倾角。长断层或弯曲断层可分成多块矩形。给定起裂点 $(h_x,h_y)$、破裂速度 $V_r$ 和额外延迟 $\Delta t_c$，子源 $c=(i,j)$ 的参数为

$$
t_c=t_0+\Delta t_c+
\begin{cases}
\sqrt{(u-h_x)^2+(v-h_y)^2}/V_r,&V_r>0,\\
0,&V_r=0,
\end{cases}
\qquad
M_c=M_0\frac{w_c}{\sum_{b\in A}w_b}.
$$

指定每块矩形的总标量矩 $M_0$ 后，取 $w_c=\mu_c D_c\Delta A_c$ 或等价的相对权重。若求绝对标量矩，需要使用 Pa、m 和 m²，结果以 N m 表示。均匀权重意味着均匀分配标量矩。剪切模量变化时，等滑移量通常需要不同权重。即使各单元滑动角不同，也有 $\sum_c M_c=M_0$。以最早的有效源时刻为 $t_*$，中点求积得到

$$
Y_\alpha(s)\simeq\sum_c M_c W_c(s)e^{-s(t_c-t_*)}
\sum_{k=1}^{6}\mathcal G_{\alpha k}(s;\mathbf x_c)H_{ck}.
$$

`qpfault.f` 展开子源，`qpgetinp.f` 按深度分组。`qpwvint.f` 对同深度子源复用径向解，施加各自的相位和波形。半径为零时按点求积。选择球冠或高斯窗时，该深度的每个有效子源还会单独平滑。应沿两个方向加密网格，比较波形，并留出覆盖最晚破裂和所需震相的时间窗。仅增加单元数不能消除点源与接收点完全重合的奇性。

(qssp-symmetry)=

### 12  子午面反射与独立格林函数

建库时震源在赤道零经度，接收点沿参考子午线。关于子午面反射，局部东、北、上坐标的变换矩阵为 $J$。球对称模型和源、台几何在反射后不变。用 $G$ 表示线性响应，极向量、轴向量和二阶对称张量分别满足

$$
\begin{aligned} J&=\operatorname{diag}(-1,1,1),\quad M'=JMJ^T,\\ G_v(M')&=JG_v(M),\quad G_a(M')=-JG_a(M),\\ G_s(M')&=JG_s(M)J^T .\end{aligned}\tag{52}
$$

令 $A,B,C,D,E,F$ 依次表示 rr、tt、pp、rt、rp、tp 单位矩张量的某个分量响应。前四个源为偶，后两个源为奇。若源与观测分量的奇偶性相反，则该道等于自身的负值，故严格为零。每个物理量的独立道数为

$$
K=4n_{\rm even}+2n_{\rm odd}.\tag{53}
$$

```text
Observable                    Even           Odd       Full    K
disp, velo, acce, gravitation Z N            E           18   10
strain, stress, their rates   EE NN NZ ZZ    EN EZ       36   20
rota, rota_rate               E              N Z         18    8
gravimeter                    scalar         -            6    4
```

在 NED 中把矩张量按方位角 $\alpha$ 转入参考系。令 $Q$ 为绕向下轴旋转 $\alpha$ 的矩阵，$m=Q^TMQ$。将水平对角项分解为平均量及差量，定义

$$
\begin{aligned}p&=\operatorname{tr}(m)/3,\quad c=m_{dd}-p,\quad h=(m_{nn}-m_{ee})/2,\\ m_{nn}&=p-c/2+h,\quad m_{ee}=p-c/2-h .\end{aligned}\tag{54}
$$

代入六基源和式。偶分量的四项依次为 EX、SS、DS、CLVD，奇分量两项为 SS、DS。横向采用 $T=-E_{\rm east}$，非对角源不另乘 2。

$$
\begin{aligned} y_+&=p(A+B+C)+h(B-C)+(-m_{nd})(-D)\\ &\quad+c[A-(B+C)/2],\\ y_-&=(-m_{ne})F+(-m_{ed})E .\end{aligned}\tag{55}
$$

(qssp-gravity)=
## 线性密度球壳的重力积分

设子层内端半径为 $b$，龙格–库塔积分的采样点或子层外端半径为 $r>b$，内端密度为 $\rho_b=\rho(b)$。在线性密度的固体和液体层中，

$$
\rho(s)=\rho_b+d(s-b),\quad d=\frac{\rho(r)-\rho_b}{r-b},\qquad \Delta M=4\pi\int_b^r s^2\rho(s)\,ds .\tag{57}
$$

被积函数是三次多项式，辛普森公式精确成立。中点密度为 $[\rho_b+\rho(r)]/2$。代入中点项并按两端密度合并系数得

$$
\Delta M=\frac{\pi(r-b)}{3}\left\{\rho_b\left[(b+r)^2+2b^2\right]+\rho(r)\left[(b+r)^2+2r^2\right]\right\}.\tag{58}
$$

`qpalloc.f` 中的 `qplinmass` 直接使用这两个正权重，避免求斜率和相近大数幂的差。$r=b$ 时增量质量为零。常密度时上式退化为均匀球壳质量。对 $r>b$，由引力和体积平均的定义得

$$
g(r)=\frac{b^2g(b)+G_N\Delta M}{r^2},\qquad \bar\rho=\frac{3\Delta M}{4\pi(r-b)(r^2+rb+b^2)} .\tag{59}
$$

旧程序的正阶固体与液体矩阵误将截距 $\rho_b-db$ 写成 $\rho(r)-db$。整个区间内的密度由此偏移 $\rho(r)-\rho_b$，产生带符号的质量误差

$$
\Delta M_{\rm old}-\Delta M=\frac{4\pi}{3}\,[\rho(r)-\rho_b]\,(r^3-b^3).\tag{60}
$$

`qpsublayer.f` 在初始分层、海水密度迭代和体积平均时均用式（58）。`qpdifmats.f`、`qpdifmatl.f` 和 `qpdifmat0.f` 也用同一公式积分至层内各采样点。界面两侧密度可以突变，包围质量和重力仍连续。大气层仍按指数密度规律积分。

可从三个微分矩阵的元素反求重力，并与分层多项式解析积分比较。检验时应覆盖密度递增、递减、常量、薄壳和从地心延伸的子层。

(qssp-code)=
## 公式、程序与参考文献

### B1  从输入模型到源面匹配的程序对照

程序入口与分层。`qpmain.f` 调用 `qpgetinp.f` 读取输入。`qpalloc.f` 保存公共状态，包括深度数 `ndepth`、频率数 `nf` 和选择开关。式（1）至（3）对应半径和频率网格。`qpsublayer.f` 划分子层，插入源面和接收面，建立 `lygrn` 与 `rec_layer`，由内部质量计算界面重力。梯度层插值见式{ref}`（51） <qssp-grid>`。`qpqmodel.f` 按式（4）和（5）更新复材料参数。

球谐度控制。分层后，`qpmain.f` 调用 `qpgetinp.f` 中的 `qpharmonics`，按式（31a）至（31d）及（31j）估算参数。`qpgrnspec.f` 中的 `reserve_radial` 分配工作区，`convert_spectra` 组合源列，`qp_trial_error` 按式（31e）至（31i）检验后决定是否按式（31k）扩展。即便只建谱，也检验全部八种谱变量。`qpwvint.f` 按第 10 节的方法单独选择角向求和阶数。

径向求解。`qpgrnspec.f` 在频率和球谐度循环中按式（27）至（31）选传播区间。`qpdecay.f` 实现解析衰减积分。按式（16）选择或混合 `qppsvkern.f` 和 `qppsvkerng.f` 的球型响应。`qpshkern.f` 独立处理环型响应，`qptmat.f` 和 `qptprop.f` 对应式（10）、（15）和（24）。

非耦合球型分支。`spbjh.f` 计算球贝塞尔函数相关量。`qpsmat.f`、`qpsmatc.f` 和 `qpsmat0.f` 分别构造固体、流体和零阶所需的基矩阵。`qpsprop.f` 与 `qpsprop0.f` 推进解基。`qpsprop.f` 的 `rebase` 将源面方向的换基同步作用于已保存的接收基，对应式（17）至（21）。

自重力分支。`qpspropg.f` 和 `qpspropg0.f` 调用 `ruku.f` 做四阶龙格–库塔积分。`qpdifmats.f`、`qpdifmatl.f`、`qpdifmat0.f` 分别给出式（12）的六维系统、式（14）的四维系统和零阶三维系统。流体到固体时按式（13）恢复法向应力，增补独立切向位移列。式（22）至（26）对应解除缩放、`cdsvd500.f` 求解跳量方程和各深度回代。

流体与梯度层的实现细节。`qpdifmatl.f` 在等温选项开启或 `ly>=lyos` 时置 `cn2rr` 为零。大气其余情形还检查稳定性并按频率修正声速和浮力项。式（A17）给出修正前的连续关系。

线性密度子层。`qplinmass` 按式（57）至（59）计算质量增量。界面重力和三个微分矩阵均采用内端与当前半径的密度。旧截距误差见式（60）。

### B2  从频谱到时序及格林函数库的程序对照

频谱写入。对每个需更新的源深，`qpmain.f` 调用一次 `qpgrnspec.f`。`pgrid` 和 `tgrid` 暂存当前频率各球谐度和接收深度的单位跳量响应，按式（32）和（33）组合六种源通道。每个接收深度单独写 U、V、W、E、F、G、P、Q 八份 Fortran 顺序无格式文件。W 和 G 只写第 4 至 6 通道。式{ref}`（49） <qssp-storage>`估计工作数组和谱数据体积。

深度选择与合成。`qpselectdepth.f` 切换接收层、文件前缀和式（45）的自由空气梯度。启用台站和物理量后，`qpmain.f` 逐深度调用 `qpwvint.f`、`qpfftinv.f`。`qpwvint.f` 读取所需谱，在路径两端均用 `disazi.f` 中的 `disazi_near` 计算几何量。在扩展子午线剖面上，纬度字段表示沿剖面的角距离坐标。源、台同经度时，程序将纬差规约至 $[-180^\circ,180^\circ]$，由其符号确定沿剖面的方位。这样，跨过 $90^\circ$ 时，沿剖面的水平位移和竖直剪应力不会因坐标轴反向而变号。按式（34）至（37）构造权重并求和。`legendre.f` 计算角函数，`taper.f` 给出截断窗。式（38）至（42）对应加权求和、位移梯度、应力和坐标旋转。程序先对基本源的频谱加权求和，再投影到各矩张量基并旋转。

在 `qpwvint.f` 中，`direct_angular` 对 $d=0$ 使用式（37b），`diff_angular` 对 $d=1,2$ 使用相邻度移位后的系数。角向移阶之前，`prepare_reference` 和 `fit_reference` 按式（39b）、（39h）从各原始谱中减去通过验证的参考项。实际差分递推仍作用于相应的角向系数，保留导数引起的移阶。`assess_tail` 与 `tail_power` 计算式（39i）和（39j）。对每个源台对，`choose_orders` 按式（39k）至（39m）选择阶次，`restore_reference` 按式（39c）至（39g）补回解析核。

源检半径相等时，`qpalloc.f` 中的 `qp_plane_basis`、`qp_plane_fit` 和 `qp_plane_subtract` 构造式（39h3）和（39h4）的参考谱，检验预留的球谐度样本并形成残差。`qpwvint.f` 的 `restore_reference` 与 `restore_inverse` 分别求和式（39h5）中的非负幂与负幂项，`project_reference` 处理角导数。重合点另行计算。`qpstart6a.f` 的 `qp_hankel_psv` 和 `qpstart2t.f` 的 SH 分支只为需要的辐射边界计算汉克尔函数比值，按层和波型缓存已计算的度数范围，直至下一轮试算或下一频率。

紧凑基。`qpgetinp.f` 的基源模式 0、1、2 分别令 `nbasis` 为 1、6、4。模式 2 设置 `compact_basis`，仅用于[第 12 节](#qssp-symmetry)参考几何。式（52）至（55）的反射奇偶性使 `qpwvint.f` 能把 tp、rp 的奇分量分别放入第 2、3 个工作槽。`qpfftinv.f` 内的 `emit` 仍按六个 RTP 标签选择槽号并跳过对称零道。源谱文件保持原样。

时域输出。`swavelet.f` 和 `brunewvlet.f` 生成式（43）及其后所述的时间函数。合成时在 `qpwvint.f` 中乘以第 11.1 节中的源窗系数。`qpfftinv.f` 组合重力仪响应并按设置滤波，`transfs2t.f` 施加折合时间相位，调用 `four1w.f` 后插值、积分或差分，按式（45）至（47）写入文本或二进制波形。

Python 接口。`create_qssp2027.py` 生成输入、校验波形并分发到库目录，`_qssp2027.py` 选择独立道并变换基，`read_qssp2027.py` 按式{ref}`（48） <qssp-storage>`定位二进制记录，按式（54）和（55）合成指定矩张量。式{ref}`（56） <qssp-compact>`估算波形存储，式{ref}`（50） <qssp-checks>`用于对照误差。独立运行无需 Python。

### 方法与文献

QSSP2027 基于 Rongjiang Wang 开发的 QSSP 2024。本版在下列论文的方法基础上，采用式（39b）至（39m）所述的参考谱拟合与选阶方案。

[Wang 与 Wang（2007），GJI 170，239–248，式（3）、（16）至（20）、（24）至（27）、第 4.3 节和第 5 节](https://doi.org/10.1111/j.1365-246X.2007.03385.x)

[Wang 等（2017），GJI 210，1739–1764，第 3.3 节式（32）至（34）](https://doi.org/10.1093/gji/ggx259)
