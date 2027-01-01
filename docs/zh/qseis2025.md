# 从 QSEIS2025 迁移到 QSEIS2027

**不推荐使用 QSEIS2025 开展新计算。** [QSEIS2027](qseis2027.md) 沿用分层半空间模型，支持多接收深度，二进制建库时直接写入 float32 波形。

## 确认已存储的物理量

已有库使用 `seek_qseis2025` 或 `read_syn(method="qseis2025", ...)` 读取。`output_observables` 的五个开关依次控制运动、体积应变、应变、应力和旋转。读取器只能合成库中已保存的物理量类别。

- `wavelet_type=0` 使用自定义矩率函数，类型 1 使用内置脉冲。两者均保存速率量，请求位移、应变或应力时读取器会执行积分。
- 类型 2 使用平滑阶跃，保存积分量。`wavelet_duration` 以原生采样间隔为单位，取非正值时使用两个间隔。
- `rotate=True` 时对称张量顺序为 EE、EN、EU、NN、NU、UU。应力单位为 Pa，非对角应变为张量剪应变。

## 重新建库与核对

1. 核实实际采样间隔 `time_window / (sampling_num - 1)`、折合时间和地球展平设置。从原始输入文件核对子波、自由表面、源半径比和波数积分参数。旧输入中的小容差 `eps_estimate_wavenumber` 可能已被舍入为零。
2. 使用 `pre_process_qseis2027` 在[新目录中建库](first-library.md)。先对齐[接收深度分组](qseis2025-multidepth.md)，再改变采样或接收点集合。2025 版上限为 8192 个时间样点，2027 版按运行时需求分配时间数组。
3. 新库用 `seek_qseis2027` 或 `read_syn(method="qseis2027", ...)` 读取。先在共同节点比较未平移的波形，再按需要用 `interpolate_type=1` 检验三线性插值。

零震中距处应选取不同的震源深度和接收深度。在新分析中使用轴线应变和应力前，请按 [QSEIS2027 的轴线极限](qseis2027-derivation.md) 重新计算。
