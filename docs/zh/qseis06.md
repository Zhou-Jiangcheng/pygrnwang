# 从 QSEIS06 迁移到 QSEIS2027

**QSEIS06 已弃用，不推荐用于新计算。** 分层半空间推荐使用 [QSEIS2027](qseis2027.md)。保留原库，在独立目录中[重新建库](first-library.md)。

## 读取已有库

`seek_qseis06` 在最接近的震源深度、接收深度和震中距节点读取 `disp`、`velo` 或 `acce`，没有 `interpolate_type` 参数。QSEIS06 使用独立读取器，不能通过 `read_syn` 调用。`rotate=True` 时分量按东、北、上排列，`only_seismograms=False` 可核对实际选取的节点。

普通矢量库缺少空间差分所需的偏移道。若旧库由 `pre_process_qseis06_strain_rate` 生成，需为差分读取器保留偏移组和 `noQ.nd`。对速度求空间导数得到应变率，结合本构关系可得应力率。对位移作相应处理则得到应变和应力。径向差分步长为 `k_dr` 乘以距离，在轴线上为零。深度方向的差分点可能跨越材料界面。

## 对齐旧库设置

- QSEIS06 的 `free_surface=True` 对应 QSEIS2027 的 `free_surface=0`，两者均保留自由表面。
- 随包 QSEIS06 的高斯源半径比固定为 0.05。对照计算取 `source_radius_ratio=0.05`，改为零会改变震源的空间分布。
- 用 `(sampling_num - 1) / time_window` 还原原生采样率。`time_reduction_velo` 为正且启用地球展平时，按接收点所在半径上的距离计算折合时间。
- 核对原生子波。类型 1 保存速率量，类型 2 保存积分量，类型 0 需保留原始自定义样值。

先在同一网格节点核对三分量运动。需要应变或应力时，在 QSEIS2027 中启用直接张量输出。比较前请核对剪切分量的符号、单位以及[坐标约定](conventions.md)。
