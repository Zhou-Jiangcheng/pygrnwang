# EDSTAT2027 静态形变

一个程序读取一份配置，在水平分层、各向同性弹性半空间中计算位移、应变、应力和倾斜。EDSTAT2027 合并了 [Wang、Lorenzo-Martín 和 Roth（2003）](https://doi.org/10.1016/S0098-3004%2802%2900111-5) 的 EDGRN 传播计算和 EDCMP 震源叠加，支持含体积变化的**全对称矩张量**和独立的三分量集中力。

## 选择计算方式

| 文件首行 | 计算内容 |
| --- | --- |
| `EDSTAT2027 RUN FULL` | 建立六张单位响应表，叠加任意数量的 MT、FORCE 和 BOTH 点源。 |
| `EDSTAT2027 RUN SHEAR` | 建立三张单位位错体积响应表，计算剪切点源、线源和矩形断层。 |
| `EDSTAT2027 RUN OKADA` | 直接用均匀半空间解析解计算位错，无需建表。 |

FULL 和 SHEAR 可以把 RUN 改为 BUILD，输入写到速度模型为止。改为 SYNTH 时保留表目录，跳过网格和模型，直接写接收点布局。复用时应保持目录和基元类型一致。一次计算对应一个接收深度。不同库及并发任务应使用独立工作目录。相对路径以运行目录为准，目录需预先建立。同名输出会被覆盖。

将下方示例保存为 `edstat2027.inp` 后运行 `edstat2027 edstat2027.inp`，也可通过标准输入提供文件名。FULL 模式的配置顺序如下。

1. 首行后写带引号并以斜杠结尾的格林函数目录。RUN 或 BUILD 依次写接收深度、水平距离网格、震源深度网格。每行网格给出点数、下限和上限。然后写波数采样参数、模型行数。模型每行按国际单位制给出编号、深度、纵波速度、横波速度和密度。同一界面用两行相同深度表示两侧参数，最后一层向下延伸至无穷远。
2. RUN 或 SYNTH 接着指定接收点布局。布局 0 写站数及括号内的北、东坐标对。布局 1 写站数和线段两端坐标。布局 2 分北、东两行写点数、下限和上限。之后写输出目录、四个 0 或 1 开关、四个文件名，顺序为位移、应变、应力、倾斜。
3. 写 `POINTS n` 及每个点源的数据。`MT` 后先给北、东、下三坐标，单位为米，再给 NN、NE、ND、EE、ED、DD 六个矩张量分量，单位为 N m。`FORCE` 后给相同的三坐标，再给北、东、下三个力分量，单位为 N。`BOTH` 只写一次位置，再依次给六个矩分量和三个力分量。向下为正。

FULL 使用 `edgrn.mss`、`edgrn.mds`、`edgrn.mcl`、`edgrn.iso`、`edgrn.fz` 和 `edgrn.fx`。SHEAR 使用 `edgrn.ss`、`edgrn.ds` 和 `edgrn.cl`。务必覆盖全部子源与接收点组合。SHEAR 可能警告并跳过超出范围的贡献，同深度零距节点可能由第一个非零半径的样本替代。该近似值不能解释为点源极限。FULL 会拒绝经过奇异节点的插值。

SHEAR 将 POINTS 段替换为断层数量和各行的编号、滑动量、上边起点北坐标、东坐标、深度、长度、宽度、走向、倾角和滑动角。长度用米，角度用度。退化成线源时输入沿宽度或长度积分的滑动量，单位为平方米，点源时输入位错体积，单位为立方米。OKADA 用一行接收深度和两个以 Pa 为单位的拉梅常数取代表目录、网格及模型，接收点、输出和位错格式不变。该解析分支仅处理位错。均匀半空间中的矩张量源和单力源请在 FULL 中给出常参数模型。

```{literalinclude} ../../fortran_src_codes/edstat2027_src/edstat2027.inp
:language: text
```

## Python 建库和读取

安装带有 EDSTAT2027 可执行文件的版本后即可运行下例。仅建库时省略震源和接收点。调用 Fortran 复用文本表时省略模型和网格参数。直接读取内存映射的二进制库时，调用 `seek_edstat2027`，传入同样的震源和接收点，无需启动 Fortran。

Python 在 FULL 建库后保留 `edgrn.mss`、`edgrn.mds`、`edgrn.mcl`、`edgrn.iso`、`edgrn.fz`、`edgrn.fx` 六张表供独立程序复用。每张表另存为按震源深度、水平距离和物理量排列的 float32 NumPy 数组，共用 `edstat2027.json` 表头。读取器用双精度累加，返回 float32。旧版五基元数组继续使用 [EDGRN/EDCMP 接口](edgrn-edcmp.md)，其中缺少体积和单力响应。

详细的传播矩阵及剪切位错积分见 [EDGRN](edgrn-derivation.md) 和 [EDCMP](edcmp-derivation.md)。以下推导展开任意矩张量和单力的跳跃条件。

```{literalinclude} ../../examples/edstat2027.py
:language: python
```

## 网格和模型范围

FULL 的径向节点数为 2–10001，SHEAR 为 2–10000，震源深度节点数均为 2–402。模型从地表开始，包含 2–1000 行，深度、速度和密度单位依次为 m、m/s 和 kg/m³。独立 Fortran 程序遇到非正横波速度时，用 $V_s=0.01V_p$ 的弹性固体近似。Python 建库要求速度为正。接收点上限为 500000，位错矩形上限为 1000，SHEAR 的离散面元总数上限为 1000000。

独立程序使用北、东、下坐标。Python 的[有限断层合成接口](finite-fault.md) `synthesize_finite_fault` 读取 FULL 二进制库，输入位置用 km，输入矩张量按 NED 排列。其返回矢量使用 ENU，对称张量顺序为 EE、EN、EU、NN、NU、UU。直接读取函数 `seek_edstat2027` 保留原生单位与坐标。

## 从静力平衡方程到六张基函数表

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

### 层内传播与震源面匹配

对于方位阶数 $m$，令 $\Phi=J_m(kr)A(\theta)$、$\Psi=J_m(kr)B(\theta)$，且 $A'=-\chi mB$、$B'=\chi mA$。把位移投影到 $\mathbf e_z\Phi$、$\nabla_h\Phi/k$ 和 $\nabla_h\Psi\times\mathbf e_z/k$，系数依次为 $U,V,W$，牵引力对应系数为 $E,F,G$。利用 $\nabla_h^2\Phi=-k^2\Phi$，散度的系数为 $U'-kV$。因此

$$
\begin{aligned}
 E&=LU'-\lambda kV,\quad F=\mu(V'+kU),\quad G=\mu W',\\
 E'&=kF,\quad F'=2\mu k^2V-\lambda k(U'-kV),\quad G'=\mu k^2W,\\
\frac{d}{dz}\begin{pmatrix}U\\ E\\ V\\ F\end{pmatrix}
 &=\begin{pmatrix}0&1/L&\lambda k/L&0\\0&0&0&k\\
 -k&0&0&1/\mu\\0&-\lambda k/L&4\mu K k^2/L&0
 \end{pmatrix}\begin{pmatrix}U\\ E\\ V\\ F\end{pmatrix},\\
\frac{d}{dz}\begin{pmatrix}W\\G\end{pmatrix}
 &=\begin{pmatrix}0&1/\mu\\ \mu k^2&0\end{pmatrix}
 \begin{pmatrix}W\\G\end{pmatrix}.
\end{aligned}
$$

状态量的撇号表示深度导数。对任一矩阵 $H$，通过有符号层厚 $h$ 的传播矩阵为 $\exp(hH)$。固结界面上位移和牵引力连续。分别从地表零牵引力条件和下半空间衰减条件出发，将两组解传播到震源面。记所得列矩阵为 $Y_u,Y_l$，则跳跃量 $b$ 决定线性组合系数

$$
\begin{pmatrix}Y_u&-Y_l\end{pmatrix}
\begin{pmatrix}a_u\\a_l\end{pmatrix}=b,\qquad
y(z_r)=Y_{u,l}(z_r)a_{u,l}.
$$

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

FULL 的数值窗为 $\exp[-(k a_r)^2]$，其中 $a_r=\max(\Delta r/2,\Delta z_s/2,10^{-3}r)$。单力在低波数处的 $U$ 或 $V$ 可按 $1/k$ 变化，乘积分测度后端点未必为零，因此单力使用区间中点积分。同深度矩张量源可能存在非零的高波数位移常数项。程序确认谱趋于稳定后减去该项，对余项数值积分，再加回常数项的解析逆变换。单力谱不采用这一常数扣除。距离仅为几个网格间隔时，尤其需要同时加密两方向网格并改变采样参数检查收敛。源检点重合时解奇异。FULL 会拒绝使用该奇异节点的插值，包括落在其相邻格内且该节点权重非零的请求。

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

检验中用复步长求震源导数，用四阶中心差分求接收点导数。在地表 $\varepsilon_{az}=0$，$\varepsilon_{zz}=-\lambda(\varepsilon_{NN}+\varepsilon_{EE})/L$。震源深度 6 km，八个接收点的距离覆盖 0 至 10 km，两方向网格间距均为 50 m 时，九个单位源中位移、应变、应力和倾斜的最大相对 $L_2$ 误差分别为 0.030%、0.049%、0.049% 和 0.052%。这些数值只适用于该网格和模型。

### 公式与程序对应关系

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
