# 静态与动态有限断层合成

`synthesize_finite_fault` 接受一个震源字典或多个断层段组成的列表。三个后端共用断层几何、最终滑动量和震源机制，根据库目录中的元数据自动选择后端。

| 格林函数库 | 接收点 | 返回值 |
| --- | --- | --- |
| [EDSTAT2027 FULL](edstat2027.md)，`edstat2027.json` | 一个三元组或同一接收深度的多个三元组 | `(None, data)`，形状为 `(分量数,)` 或 `(站数, 分量数)` |
| [QSEIS2027](qseis2027.md) 或 [QSSP2027](qssp2027.md)，`green_lib_info.json` | 一个三元组 | `(time_s, data)`，形状为 `(分量数, 采样数)` |

## 倾斜断层的静态应力

可复用{ref}`快速入门 <quick-edstat>`的 FULL 库，或在源码仓库根目录运行 `python examples/edstat2027.py` 建库。下例有两个接收点、三个有效子断层和一个零滑动单元。统一接口的位置用 **km**，返回 float32 应力，单位为 Pa，按 **EE、EN、EU、NN、NU、UU** 排列。原生 `seek_edstat2027` 接口的位置用米，返回 NED 分量。

```python
from pygrnwz.finite_fault import synthesize_finite_fault

fault = dict(
    shape="rectangle", center=(0., 0., 6.1), length_km=2., width_km=0.4,
    n_strike=2, n_dip=2, strike_deg=15., dip_deg=30., rake_deg=90.,
    slip_m=[[0.1, 0.2], [0., 0.15]], shear_modulus_pa=30e9,
)
time_s, stress = synthesize_finite_fault(
    "edstat-example", fault, [[3., 4., 0.], [-2., 1., 0.]], output_type="stress",
)
assert time_s is None and stress.shape == (2, 6)
```

静态输出支持 `disp`（东、北、上，单位 m）、`strain`（张量剪应变）、`stress` 和 `tilt`（相对于向下铅垂线的东、北倾斜，单位 rad）。静态点源可以单独给出 `force_n=(FN, FE, FD)`，单位为 N，也可以与 `tensor_nm` 同时给出。静态场只使用最终滑动或总矩，忽略时间函数、破裂延迟和上升时间。请省略 `sampling_num` 和 `start_time_s`。两类元数据应放在不同目录。

## 两个子断层的破裂示例

在仓库根目录运行{ref}`区域算例 <quick-regional>`，随后任选一个点源库合成应力波形。

```console
python examples/qseis2027.py
python examples/qssp2027.py
python examples/finite_fault.py examples/output/qseis2027/library --output-type stress
python examples/finite_fault.py examples/output/qssp2027/library --output-type stress
```

```python
from pygrnwz.finite_fault import synthesize_finite_fault

library = "examples/output/qseis2027/library"
fault = dict(
    shape="rectangle", top=(-2., -1., 10.), length_km=4., width_km=2.,
    strike_deg=0., dip_deg=0., n_strike=2, n_dip=1,
    shear_modulus_pa=30e9, slip_m=[[0.10, 0.25]], rake_deg=[[20., 45.]],
    hypocenter_km=(1., 1.), rupture_velocity_km_s=2., rise_time_s=4.,
)
time_s, stress_pa = synthesize_finite_fault(
    library, fault, receiver=(600., 0., 3.), output_type="stress",
)
```

两个子断层的面积均为 4 km²，标量地震矩分别为 $1.2\times10^{16}$ 和 $3.0\times10^{16}$ N m，破裂时间分别为 0 和 1 s。两个中心的北向偏移分别为 −1 和 +1 km。示例库仅包含一个震源深度，因此采用水平断层。300 km 的距离间隔适合演示接口，定量研究近场波形时需加密网格。两个示例库保留的原始脉冲不同，跨后端比较振幅前应先匹配震源时间函数。

## 震源参数

`coordinates="local"` 使用（北向距离，东向距离，深度），单位均为 km。`coordinates="geographic"` 使用（纬度，经度，深度），单位依次为度、度和 km。深度向下为正。`receiver` 的坐标约定与震源相同。

| `shape` | 参考点 | 尺度与积分网格 |
| --- | --- | --- |
| `"point"`（默认） | `center` | 单个点源 |
| `"rectangle"` | `top`，沿走向的上边缘起点，或 `center`，断层中心 | `length_km`、`width_km`、`n_strike` 和 `n_dip`，两个方向的格数均默认为 1 |
| `"disk"` | `center` | `radius_km`、`n_radius` 和 `n_azimuth`，后两项默认分别为 4 和 12 |
| `"gaussian"` | `center` | `sigma_km`，径向和方位格数与圆盘相同，在四倍标准差处截断 |

```python
source = dict(center=(0., 0., 10.), moment_nm=4.2e16,
              strike_deg=0., dip_deg=0., rake_deg=45.)
disk = dict(source, shape="disk", radius_km=2., n_radius=8, n_azimuth=16)
gaussian = dict(source, shape="gaussian", sigma_km=0.5)
time_s, motion_m = synthesize_finite_fault(library, disk, (600., 0., 3.))
```

- 给出 `strike_deg`、`dip_deg`、`rake_deg` 和总标量地震矩 `moment_nm`。可选的 `weights` 指定各格的相对矩权重。面源也可以改用 `shear_modulus_pa` 和 `slip_m` 计算各格地震矩。点源还可直接使用 `tensor_nm`，在北、东、下（NED）坐标系中按 NN、NE、ND、EE、ED、DD 排列，单位为 N m。
- `rake_deg`、`weights`、`slip_m`、`shear_modulus_pa`、`onset_s` 和 `rise_time_s` 可取标量，或可广播到 `(n_dip, n_strike)` 或 `(n_radius, n_azimuth)` 的数组。权重或滑动量为零的网格不参与计算。各格若使用不同的采样矩率序列 `moment_rate`，可拆成多条震源记录。
- 动态显式面积积分要求建库时使用 `source_shape="point"`，半径为零。程序检查元数据，避免在已有空间平滑的基础上重复积分。使用早期 QSEIS 库时需核对原输入中的 `source_radius_ratio` 是否为零。可用单个点源记录直接读取已带空间窗的库。求解器中的空间窗在建库时生效，本节的面积积分在指定倾角的断层平面上进行。
- 动态计算返回 `(time_s, data)`，采样间隔与库一致。`data` 为 `float32` 数组，形状为（分量数，采样点数）。矢量按东、北、上（ENU）排列，对称张量按 EE、EN、EU、NN、NU、UU 排列，剪应变取张量分量。标量保留一行。

两个动态后端均支持 `disp`（m）、`velo`（m/s）、`acce`（m/s²）、`strain`（无量纲）、`stress`（Pa）、`rota`（rad）以及对应的 `strain_rate`、`stress_rate` 和 `rota_rate`，速率单位为相应物理量的单位除以秒。QSEIS2027 另有 `volume`（体积应变），QSSP2027 另有 `gravitation` 和 `gravimeter`（m/s²）。建库时需启用所需物理量。

## 从波动方程到震源面积积分

{ref}`QSEIS2027 推导 <qseis-finite>`和 {ref}`QSSP2027 推导 <qssp-finite>`给出了各自的线性算子和边界条件。记波动算子为 $\mathcal L$，单位脉冲力产生的位移格林张量为 $G_{ij}$。断层面 $\Sigma$ 上的位错等效为面分布的力偶，$m_{jk}$ 为单位面积的矩张量。星号表示时间卷积。

$$
\begin{aligned}
\mathcal L_{i\ell}G_{\ell j}(\mathbf x,\boldsymbol\xi,t)
 &=\delta_{ij}\delta_3(\mathbf x-\boldsymbol\xi)\delta(t),\\
b_j(\mathbf x',t)
 &=-\partial_{x'_k}\int_\Sigma m_{jk}(\boldsymbol\xi,t)
    \delta_3(\mathbf x'-\boldsymbol\xi)\,dA,\\
u_i(\mathbf x,t)&=\int G_{ij}(\mathbf x,\mathbf x',\cdot)*b_j(\mathbf x',\cdot)\,d^3x'\\
 &=\int_\Sigma \partial_{\xi_k}G_{ij}(\mathbf x,\boldsymbol\xi,\cdot)
   *m_{jk}(\boldsymbol\xi,\cdot)\,dA .
\end{aligned}
$$

对空间坐标分部积分，将导数移至格林张量的震源坐标，两个负号相消。任意线性接收量的算子均可移入积分号内。点源读取函数完成矩张量收缩和物理量转换，保留建库时的震源脉冲。

走向 $\phi$ 自北顺时针增加，倾角 $\delta$ 向走向右侧量取，滑动角 $\lambda$ 从走向向上倾方向为正。NED 坐标系下，$\mathbf a$ 沿走向，$\mathbf b$ 沿下倾方向，$\mathbf n$ 为向上的法向量，$\mathbf d$ 为滑动方向。将各向同性刚度张量与面积 $A$ 上的位移间断 $D\mathbf d$ 和法向量收缩。由于 $\mathbf d\cdot\mathbf n=0$，体积项消失。

$$
\begin{aligned}
\mathbf a&=(\cos\phi,\sin\phi,0),\\
\mathbf b&=(-\sin\phi\cos\delta,\cos\phi\cos\delta,\sin\delta),\\
\mathbf n&=\mathbf b\times\mathbf a,\qquad
\mathbf d=\cos\lambda\,\mathbf a-\sin\lambda\,\mathbf b,\\
M_{jk}&=A C_{jk\ell m}D d_\ell n_m
      =\mu A D(d_j n_k+n_j d_k),\\
M_0&=\sqrt{M_{jk}M_{jk}/2}=\mu A D .
\end{aligned}
$$

最后一式利用了法向量和滑动方向均为单位矢量且彼此正交。将断层分成 $N$ 个面积相等或空间分布积分相等的单元后，可用两种方式给出各格标量地震矩。

$$
M_{0i} =
\begin{cases}
M_0 w_i/\sum_j w_j, & \text{moment},\\
\mu_i D_i A_{\rm eff}/N, & \text{slip}.
\end{cases}
$$

权重默认为 1。第一式保证各格标量地震矩之和等于给定总量。各格滑动角不同时，矩张量求和后再求标量矩，可能因机制抵消而得到更小的值。

## 断层平面上的积分

矩形断层沿走向和下倾方向分别用从零开始的下标 $j,k$。中点积分将断层面积均分。因子 $10^6$ 将 km² 换算为 m²。

指定 `center` 时，先将 $(u_i,v_i)$ 减去 $(L/2,W/2)$ 再计算空间偏移。起裂点坐标仍以上边缘起点为原点。

$$
\begin{aligned}
\boldsymbol\xi_i&=\boldsymbol\xi_0+u_i\mathbf a+v_i\mathbf b,\\
u_i&=(j+1/2)L/N_s,\quad v_i=(k+1/2)W/N_d,\quad
A_{\rm eff}=10^6 LW.
\end{aligned}
$$

圆形面源以中心为原点。极坐标变换的面积雅可比为 $r$。将径向分布 $f$ 的累积积分等分，在各区间的累积积分中点取样。

$$
\begin{aligned}
u_i&=r_i\cos\theta,\qquad v_i=r_i\sin\theta,\qquad
\theta=2\pi j/N_\theta,\qquad q=(k+1/2)/N_r,\\
q&=\frac{\int_0^{r_i}r\,f(r)\,dr}{\int_0^{r_{\max}}r\,f(r)\,dr},
\qquad A_{\rm eff}=10^6\,2\pi\int_0^{r_{\max}}r\,f(r)\,dr .
\end{aligned}
$$

均匀圆盘在半径 $a$ 内取 $f=1$。高斯面源在 $4\sigma$ 内取 $f=\exp[-r^2/(2\sigma^2)]$。积分并反解半径可得

$$
\begin{aligned}
r_{\rm disk}&=a\sqrt q,\qquad &A_{\rm disk}&=10^6\pi a^2,\\
r_{\rm Gaussian}&=\sigma\sqrt{-2\ln[1-q(1-e^{-8})]},\qquad
&A_{\rm Gaussian}&=10^6\,2\pi\sigma^2(1-e^{-8}).
\end{aligned}
$$

标量 `slip_m` 对圆盘指定均匀滑动量，对高斯面源指定中心峰值滑动量。数组形式则对每格的径向分布分别缩放。

## 静态叠加与坐标变换

将运动方程的加速度项置零，分部积分将力偶源的空间导数转移到静态单力格林张量上。记滑动方向为 $d$、单位法向量为 $n$、面元面积为 $A_i$（m²）、滑动量为 $D_i$（m）、单力为 $P$（N），则

$$
\begin{aligned}
M_{jk}^{(i)} &= \mu_i A_i D_i (d_j n_k+n_j d_k),\\
u_l^{\rm stat}(\mathbf x) &=
\sum_i\left[
  \partial_{\xi_k}G^{\rm stat}_{lj}(\mathbf x,\boldsymbol\xi_i) M_{jk}^{(i)}
  +G^{\rm stat}_{lj}(\mathbf x,\boldsymbol\xi_i)P_j^{(i)}
\right],\\
B &= \begin{pmatrix}0&1&0\\1&0&0\\0&0&-1\end{pmatrix},
\quad u_{\rm ENU}=Bu_{\rm NED},\quad
T_{\rm ENU}=BT_{\rm NED}B^{\mathsf T}.
\end{aligned}
$$

将位移梯度对称化得到应变，再由胡克定律得到应力。{ref}`EDSTAT2027 六张径向表 <edstat-full>`已包含这些导数。双精度累加后转换坐标并舍入。单个静态库仅对源深和距离插值，设 `interpolate_type=0` 可选最近节点。源检重合节点不能获得非零插值权重。地理坐标按半径 6371 km 的球面计算距离和初始方位角，EDSTAT2027 用震源处切平面上的北、东分量计算，无需额外旋转接收端。

## 动态波形的接收端旋转

局部平面模式取 $u\mathbf a+v\mathbf b$ 的水平分量 $(N,E)$，深度为 $z_0+v\sin\delta$。地理坐标模式将同一水平偏移投影到半径 $R=6371$ km 的球面，从参考点的纬度和经度 $(p_0,l_0)$ 出发沿大圆弧正算。以下角度均用弧度。各格走向相对于当地北向量取。

$$
\begin{aligned}
h&=\sqrt{N^2+E^2}/R,\qquad \psi=\operatorname{atan2}(E,N),\\
p&=\arcsin(\sin p_0\cos h+\cos p_0\sin h\cos\psi),\\
l&=l_0+\operatorname{atan2}(\sin\psi\sin h\cos p_0,\cos h-\sin p_0\sin p).
\end{aligned}
$$

设接收点纬度和经度为 $(b,l+\Delta l)$。将接收点的径向单位矢量投影到震源处的北、东、径向基矢，得到 $X,Y,Z$，从而求出弧长和出射方位角 $\alpha$。交换两端再反转射线方向，得到接收点处的传播方位角 $\beta$。

$$
\begin{aligned}
X&=\cos p\sin b-\sin p\cos b\cos\Delta l,\qquad Y=\cos b\sin\Delta l,\\
Z&=\sin p\sin b+\cos p\cos b\cos\Delta l,\\
r&=R\operatorname{atan2}(\sqrt{X^2+Y^2},Z),\qquad
\alpha=\operatorname{atan2}(Y,X),\\
\beta&=\operatorname{atan2}(\cos p\sin\Delta l,
  \sin b\cos p\cos\Delta l-\cos b\sin p).
\end{aligned}
$$

点源读取函数用 $\alpha$ 计算辐射系数并旋转到 ENU。叠加前用 $\gamma=\beta-\alpha$ 修正接收点的传播方向。局部平面模式下 $\gamma=0$。标量保持不变。对跖点的大圆传播方向不唯一。

$$
Q=\begin{pmatrix}\cos\gamma&\sin\gamma&0\\-\sin\gamma&\cos\gamma&0\\0&0&1\end{pmatrix},
\qquad \mathbf v'=Q\mathbf v,\qquad T'=QTQ^\mathsf T .
$$

## 破裂时间、矩率与统一时间轴

给定 `rupture_velocity_km_s` 时，破裂前缘从本段断层平面上的 `hypocenter_km=(u_h, v_h)` 出发，默认起点为 $(0,0)$。未给定速度时仅使用指定的起始时间。

$$
\tau_i=t_i^{\rm onset}+\frac{\sqrt{(u_i-u_h)^2+(v_i-v_h)^2}}{V_r}.
$$

各格默认保留库中的原始脉冲。若需附加因果滤波器 $h$，可给出按库采样间隔取样的非负相对矩率序列 `moment_rate`，程序将其除以样本总和。也可以给出 `rise_time_s` $T>0$，在 $[0,T]$ 内采用 $s(t)=[1-\cos(2\pi t/T)]/T$。附加卷积保留库中已有的时间函数。若建库时已包含目标震源时间函数，应省略这两项。

令 $x=t/T$、$w=2\pi$，对各采样区间内的脉冲及其一阶矩积分。

$$
\begin{aligned}
F(x)&=\int_0^x(1-\cos wy)\,dy=x-\sin(wx)/w,\\
G(x)&=\int_0^x y(1-\cos wy)\,dy
=x^2/2-x\sin(wx)/w+(1-\cos(wx))/w^2,\\
x_j&=\min(j\Delta t/T,1),\\
m_j&=F(x_{j+1})-F(x_j),\\
p_j&=(T/\Delta t)[G(x_{j+1})-G(x_j)]-jm_j .
\end{aligned}
$$

将 $m_j-p_j$ 分配给第 $j$ 个采样点，将 $p_j$ 分配给第 $j+1$ 个采样点。求和得到 $\sum h[k]=1$ 和 $\sum k\Delta t\,h[k]=T/2$，持续时间无需为采样间隔的整数倍。

对震源深度、接收深度和距离分别寻找邻近节点。每一维使用线性权重 $(1-f,f)$，其中 $f=(x-x_0)/(x_1-x_0)$。三维权重相乘，得到子源 $i$ 对库节点 $a$ 的权重 $W_{ia}$。设置 `interpolate_type=0` 可改用最近节点。坐标超出库范围或插值涉及点源与接收点重合的奇异节点时，程序报错。

QSSP 的节点起始时间 $t_{0a}$ 为 `time_reduction`。QSEIS 在折合速度为正时取 $r_a/V_{\rm red}$，其余情形取零。使用地球展平变换时，距离 $r_a$ 还需乘以 $(R-z_{ra})/R$。因此每条记录 $g_{ia}$ 都有自己的时间起点。记接收点旋转算子为 $\mathcal R_i$，统一时间轴上的结果为

$$
\begin{aligned}
d_{ia}&=(t_{0a}+\tau_i-t_{\rm start})/\Delta t,\qquad
B(x)=\max(1-|x|,0),\\
y[n]&=\sum_{i,a}W_{ia}\sum_{m,k}h_i[k]\,
\mathcal R_i g_{ia}[m]\ B(n-m-k-d_{ia}).
\end{aligned}
$$

三角形插值函数把每个样本分配到邻近两个时刻，原始记录开始前按零处理，无循环回绕。`start_time_s` 默认取加破裂延迟前各节点最早的起始时间。`sampling_num` 默认为库的记录长度。请求的结束时刻应落在所有延迟记录的结束时刻以内。若晚到波或滤波尾部超出时间窗，应延长建库时窗。程序采用双精度累加，最终转换为 `float32`。

检验收敛性时，应分别加密格林函数库网格和面源积分网格，并结合最高保留频率和最短上升时间检查采样间隔。单个点源落在库节点上且不加延迟或滤波时，应在原始时间轴上复现点源读取结果。
