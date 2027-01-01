# 参数、单位与取值

分层弹性半空间的静态计算推荐使用 [EDGRN 与 EDCMP](edgrn-edcmp.md)。动态计算按地球模型选择，分层半空间推荐使用 [QSEIS2027](qseis2027.md)，球形地球推荐使用 [QSSP2027](qssp2027.md)。

**不推荐**使用 QSEIS06、QSEIS2025、SPGRN2012、SPGRN2020 或 QSSP2020 开展新的动态计算。这五个后端的接口保留用于读取旧库和复现已有结果。

在调用函数前，先确认参数属于建库还是读取。比如，`sampling_interval` 是建库时的
秒数，`srate` 是读取时的 Hz。它们可以不同。下表按用途归类，函数的参数顺序、
必填项和默认值见[接口速查](api.md)。同名参数在不同后端的差别在表内单独列出。

## 从两套 2027 示例选择参数

[入门示例](first-library.md)分别演示多接收深度的建库与读取。[区域对比](backend-comparison.md)统一震源、台站、有效矩率脉冲和采样网格，用于比较波形。以下采样率均对应原生时间间隔。

| 设置 | QSEIS2027 入门 | QSSP2027 入门 | 两后端区域对比 |
| --- | --- | --- | --- |
| `receiver_depth_list`（km） | `[0, 3, 7]` | `[0, 3, 10, 15]` | `[3]` |
| 震中距（km） | 15、30、45 | 300、600、900 | 300、600、900 |
| `sampling_interval`（s） | 0.5 | 4 | 2 |
| `srate`（Hz） | 2 | 0.25 | 0.5 |
| `time_window`（s） | 31.5 | 124 | 1022 |
| 原生点数 | 64 | 32 | 512 |

区域对比在完整记录上匹配震源后，再保留 0–510 s 的 256 点。QSEIS2027 的 `wavelet_duration=2` 表示两个采样间隔。将原生脉冲替换为与 QSSP2027 的 `source_duration=32` 相同的 32 s 矩率脉冲，详见[震源时间函数](conventions.md)。

## 目录、文件和任务

| 参数 | 含义与用法 |
| --- | --- |
| `method` | `read_syn` 的动态后端名称。新建动态库使用 `qseis2027` 或 `qssp2027`，旧库可选 qseis06、qseis2025、spgrn2012、spgrn2020 或 qssp2020。静态库单独使用 `seek_edcmp2` 或 `seek_edcmp2_bulk` 读取 |
| `path_green` | 建库、读库时使用含 `green_lib_info.json` 的库根目录。单独调用 `create_tpts_table` 时，QSEIS2027 传入库根目录，QSSP2027 传入其 `GreenFunc/` 子目录 |
| `green_info` | 预先读入的库元数据字典。重复读取同一套库时可复用 |
| `path_greenfunc`、`green_depth` | 原生波形或元数据目录、GreenInfo 文件名对应的震源深度（km） |
| `path_nd`、`nd_file` | 传播模型或走时模型的 ND 路径。先确认调用方要求四列还是六列 |
| `path_bin` | 旧版 QSEIS06 差分预处理保留的兼容参数，当前执行器不依靠此参数选择程序 |
| `read_name` | 直接合成 QSSP 的结果子目录。默认 hash 按几何、机制与输出选择生成 |
| `output_observables` | 建库时选择可用输出。开关的个数与次序因后端而异，请查相应教程 |
| `processes_num`、`N_each_group` | 预处理任务分组用的进程数、QSEIS 每个距离组的节点数。后者不超过 101 |
| `receiver_depth_mode` | QSEIS2027 和 QSEIS2025 的接收深度计算方式。`multi` 共享传播计算，`grouped` 保留各深度的积分网格并在网格兼容时共享传播，`single` 逐深度启动 |
| `receiver_depth_batch_size` | 每批接收深度数上限。QSEIS2027 和 QSEIS2025 可指定 1–500，QSSP2027 可指定正整数。默认 `None` 时，QSSP2027 把同一震源深度的所有接收深度合为一批 |
| `basis_mode` | QSSP2027 默认 `spgrn` 仅保存独立响应。`full` 保存六个矩张量基的全部分量。详见[存储格式](storage.md) |
| `memory_per_job_gb` | 每个并发任务的内存估计，用来发出内存提示。程序不会据此自动限制并发数 |
| `check_finished`、`max_retries` | 是否跳过已完成并通过检查的任务、失败后额外尝试的次数。模型改变后请另建目录 |
| `check_finished_tpts_table` | 是否复用已经存在的走时表。换模型或网格后要重算 |
| `check_values` | 在完整性检查中增加数值检查，例如排查非有限值 |
| `convert_pd2bin`、`remove_pd` | 两个 2027 后端默认均为 `True`，直接写二进制。只将 `remove_pd` 设为 `False` 会同时保留文本和二进制文件，将 `convert_pd2bin` 设为 `False` 则只写文本 |
| `convert_bulk`、`remove` | EDCMP 汇总转换开关、转换后是否删除文本。按实际接口选择 |

## 深度、位置和距离

| 参数 | 含义与用法 |
| --- | --- |
| `event_depth_list`、`receiver_depth_list`、`obs_depth_list` | 建库的源深、接收深度或静态观测深度列表，km，深度向下为正 |
| `grn_source_depth_range`、`grn_source_delta_depth` | 静态源深起止范围及间距，km |
| `dist_range`、`grn_dist_range` | 震中距的起止值，km。读取时以实际节点为准 |
| `delta_dist`、`grn_delta_dist`、`delta_dist_range` | 距离步长或 SPGRN 的两端步长，km。两端步长相同表示请求等距采样 |
| `event_depth_km`、`receiver_depth_km`、`dist_km`、`dist_in_km` | 查询位置的源深、接收深度、震中距，km |
| `event_lat`、`event_lon`、`receiver_lat`、`receiver_lon` | 直接计算 QSSP 的震源、接收点纬度和经度，度 |
| `az_deg`、`az_in_deg` | 从北顺时针指向台站的方位角，度 |
| `event_depth_km_arr`、`receiver_depth_km_arr`、`dist_km_arr`、`az_deg_arr` | 静态批量查询。每个数组的第 i 项描述同一条查询，长度要一致 |
| `ind`、`dist_idx` | 走时表或距离表的下标，从 0 开始。它们不是以 km 表示的距离 |
| `depth_node`、`rec_node` | 缓存中已有的源深和接收深度节点，km |

## 计算时窗与物理设置

| 参数 | 含义与用法 |
| --- | --- |
| `sampling_interval`、`time_window` | 采样间隔、输出时间窗跨度，秒。包含首尾时，等步长 N 点的跨度是 (N−1)Δt |
| `spec_time_window` | 球形后端的频谱计算时间窗，秒。要覆盖输出窗，并给晚到波留出余量 |
| `time_reduction`、`time_reduction_velo` | QSSP 记录起时（s）和 QSEIS 折合速度（km/s），量纲不同 |
| `green_before_p`、`t0`、`v0` | SPGRN2020 在 P 前预留的秒数。SPGRN2012 用 t0（s）和 v0（km/s）确定距离折合时间 |
| `max_frequency`、`anti_alias` | 最高请求频率（Hz）和无量纲混叠抑制因子。后者通常取 0 与 1 之间的小正数 |
| `max_slowness` | 慢度上限，s/km。QSSP2027 的 0 表示根据速度模型和源、接收深度自动估算。SPGRN2020 的 0 选择全波场，QSSP2020 要求正值 |
| `min_harmonic`、`max_harmonic` | QSSP 低频截断基数和球谐度上限，求和仍从零阶开始。QSSP2027 可分别设为 0 自动估算。上限为正值时须至少为 12 且不小于基数 |
| `harmonic_tolerance` | QSSP2027 径向谱自适应截断的相对容差。0 关闭，取值范围为 `[0, 1)`。默认 `None` 在任一界限自动估算时取 `1e-4`，否则取 0 |
| `expos`、`analytic_decay` | QSSP2027 的衰减阈值和解析积分开关，默认分别为 `24.0`、`True`。改变后需重算频谱 |
| `gravity_fc`、`gravity_harmonic` | 自引力计算的频率与球谐度上限，同时为 0 时关闭 |
| `cal_sph`、`cal_tor` | 分别控制球型与环型振动。需要完整三分量时通常都开启 |
| `cal_gf`、`cal_spec` | SPGRN 用 1、QSSP 用 True 计算新频谱。复用前核对模型和频率网格 |
| `turning_point_filter`、`turning_point_d1`、`turning_point_d2` | QSSP 转向点筛选开关和两个深度边界，km |
| `free_surface_filter`、`free_surface` | 保留自由表面反射时，QSSP 用 1，QSEIS2027 和 QSEIS2025 用 0，QSEIS06 用 True |
| `physical_dispersion`、`flat_earth_transform` | 球形后端物理频散修正、QSEIS 地球展平开关 |
| `earth_model_layer_num` | 参与计算的模型数据行数。界面两侧的同深度行要分别计数 |
| `wavelet_type`、`wavelet_duration` | QSEIS 的源函数类型与持续采样间隔数。自定义类型 0 需提供矩率样值 |
| `source_duration`、`source_radius` | 球形后端的震源持续时间（s）与源半径（km）。半径 0 表示点源 |
| `source_radius_ratio` | QSEIS2027 和 QSEIS2025 的无量纲高斯空间平滑系数。0 为点源对照 |
| `slowness_int_algorithm`、`slowness_window` | QSEIS 积分方案和四个依次排列的慢度窗端点（s/km）。0 号方案计算全波场 |
| `eps_estimate_wavenumber`、`wavenumber_sampling_rate` | 波数截断容差和空间过采样系数。用多组参数检查收敛性 |
| `k_dr`、`dz`、`diff_accu_order` | QSEIS06 差分的相对径向步长、竖向步长（km）、精度阶数（2、4、6、8） |
| `layered`、`lam`、`mu` | 分层或均匀半空间选择、拉梅参数 λ 和剪切模量 μ（Pa） |

## 合成、缓存和处理

| 参数 | 含义与用法 |
| --- | --- |
| `focal_mechanism`、`focal_mechanisms`、`focal_mechanism_arr` | 单个机制、同一位置的多套机制、或静态批量查询的逐行机制，格式见[科学约定](conventions.md) |
| `output_type`、`rotate` | 指定物理量和分量坐标。动态矢量旋转后为东、北、上 |
| `interpolate_type` | 0 取最近网格点，1 在支持的后端中作空间插值 |
| `srate`、`before_p`、`pad_zeros` | 输出采样率（Hz）、P 前秒数、是否以震源起时为零。后两个选项互斥 |
| `shift`、`model_name` | 是否重算到时并移动波形，以及使用的模型。材料查询中的 model_name 只接受 ak135fc 或四列 ND 文件 |
| `center_source` | QSSP 直接合成时是否提前半个震源持续时间，按原生采样点取整 |
| `only_seismograms` | 常规动力学读取器设为 False 时，除波形外还返回走时及最近节点信息 |
| `freq_band`、`butter_order`、`zero_phase` | 频带端点（Hz）、巴特沃斯阶数、是否双向滤波。单边滤波时将另一端设为 None |
| `cache`、`max_blocks` | QSSP2027 和 SPGRN2020 的缓存实例与可保留的基解块数 |
| `n_cols`、`n_keep` | 取基解时保留的原生样本数、完成处理后的输出样本数 |
| `check_convert_pure_dp`、`times_mu` | EDCMP 是否投影为双力偶、是否保留剪切模量因子。缩放示例见[静态计算](edgrn-edcmp.md) |
| `area_km_sq`、`area_km_sq_arr`、`slip_m_arr` | 单个面积、逐条面积（km²）和逐条滑移量（m） |
| `strain` | 应变或应变率，形状 (6, N)，顺序 EE、EN、EU、NN、NU、UU |
| `phases_list`、`dist_km_list`、`max_workers` | 要查询的震相、按写表顺序排列的距离（km）、走时计算的并行工作进程上限 |

## 科学计算辅助函数

| 参数 | 含义与用法 |
| --- | --- |
| `strike`、`dip`、`rake` | 走向、倾角和滑动角，度 |
| `M0`、`mt`、`flag`、`convert_flag` | 标量矩（N m）、矩张量分量、坐标标记和转换方向（ned2rtp 或 rtp2ned） |
| `points`、`degree` | 二维点集 (N, 2) 和逆时针旋转角（度） |
| `tensor`、`gamma` | 每行一个六分量对称张量，形状 (N, 6)。旋转角用弧度 |
| `r`、`t`、`z` | 径向、横向与竖向波形，竖向向上为正 |
| `lat`、`lon`、`dep`、`r0` | 纬度和经度为度，地心坐标转换的深度、参考球半径为米 |
| `lat0`、`lon0`、`dep0`、`lat1`、`lon1`、`dep1` | 局部坐标转换的参考点与目标点，遵循上一行的单位 |
| `r_earth`、`r_ned` | 地心直角坐标和局部北、东、下分量，米 |
| `data`、`taper_length`、`max_percentage` | 待处理数组、每端渐变窗长度（点）、未给长度时每端所占比例 |
| `srate_old`、`srate_new`、`N_new` | 原始和目标采样率（Hz）、线性插值的目标点数 |
| `tau` | 生成半正弦平方震源率函数时的持续秒数 |
| `v_min`、`v_max`、`delta` | 网格起点、至少要覆盖的终点、步长。最后一个网格点可能超过 v_max |
| `with_Q`、`depth`、`depth_in_km` | 读取 ND 文件时是否包含 Qp 和 Qs，以及材料查询深度（km） |
| `path_layerd_dat`、`path_output` | 分层厚度表文件、转换后的输出路径。厚度表的厚度单位为米 |
| `path_crust1`、`path_ak135` | CRUST1 数据目录和 AK135 模型路径 |
| `layered_crust`、`no_low_velo_layer` | 地壳是否按常数层处理、是否移除导致拼接处出现人为低速层的浅部地幔行 |
