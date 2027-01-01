# 从 SPGRN2012 迁移到 QSSP2027

**SPGRN2012 已弃用，不推荐用于新计算。** 球形地球推荐使用 [QSSP2027](qssp2027.md)。与新版结果对比前，先还原 SPGRN2012 库的物理时间轴和实际震源时间函数。

## 恢复每道记录的时间起点

SPGRN2012 按距离计算折合时间。若震中距 $r$ 以 km 计，折合速度 $v_0$ 以 km/s 计，则原生起点为 $t_0+r/v_0$ 取到最接近的整秒。应从记录头读取实际起点，并用 $t_i=t_{\rm start}+i\Delta t$ 恢复时间轴。实际台站距离以保存的 `dist_list` 为准。

即使 `shift=False`，`seek_spgrn2012` 也需要 `GreenFunc` 各深度组合目录中的 `tp_table.bin` 和 `ts_table.bin`。若缺少走时表，用原模型、原深度和实际距离调用 `create_tpts_table` 补齐。详见 [TauP 走时](taup.md)。

## 匹配震源和输出量

原生记录是速度响应。`source_duration=0` 产生脉冲响应，需核对求解后是否另行施加了矩率脉冲。若使用脉冲库，先在完整速度记录上卷积目标震源时间函数，再积分和截窗。重复施加震源会同时改变时间和振幅。

旧读取器用 `output_type="velo"` 返回速度，用 `"disp"` 积分得到位移，用 `"acce"` 后向差分得到加速度。优先核对速度，便于区分震源与时标差异和积分带来的差异。

## 改用 QSSP2027

设置 `cal_spec=True` [重新建库](first-library.md)，在 `output_observables` 中启用速度。选择能覆盖所有距离旧记录的 `time_reduction` 和 `time_window`。QSSP2027 即使采用 `basis_mode="spgrn"`，仍按统一的起点设窗。先在共同网格节点和重叠时段比较波形，再启用走时校正或插值。
