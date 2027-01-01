# 从 SPGRN2020 迁移到 QSSP2027

**不推荐使用 SPGRN2020 开展新计算。** [QSSP2027](qssp2027.md) 采用 `basis_mode="spgrn"` 时，每类极矢量只保存十条独立记录。该设置选择矩张量基底。两个求解器仍各自采用原有的文件结构和时间约定。

## 恢复以 P 到时为参考的时间窗

SPGRN2020 中的 `green_before_p` 表示相对直达 P 波的提前量 $t_{\rm lead}$。程序将 $t_P-t_{\rm lead}$ 取到最接近的整秒。使用每道记录头保存的实际起点，并从 `green_lib_info.json` 获取 `dist_list` 和 `samples_num`。走时表 `tptable.dat`、`tstable.dat` 含 Fortran 记录标记，慢度单位为 s/m。

`seek_spgrn2020` 默认保留原生时间窗。`before_p` 在读取时重新指定 P 前窗口，`pad_zeros=True` 将首点置于发震时刻，两者互斥。`shift=True` 按请求位置校正走时。检查原始时间轴时应关闭这项校正。

## 比较相同物理量

SPGRN2020 由十道速度响应合成三分量。请求 `disp` 时，读取器对重采样后的速度积分，请求 `acce` 时则作后向差分。QSSP2027 分别保存所选物理量。若要比较速度，请在建库时启用 `velo`。两个读取器均设 `rotate=True` 可得到东、北、上分量。

[用 QSSP2027 重建库](first-library.md)时取 `cal_spec=True`，设置能覆盖所有台站的共同 `time_reduction` 与 `time_window`。对齐震源时长与半径、衰减、带宽、重力和模态开关。SPGRN2020 的 `max_slowness=0` 表示计算全波场。QSSP2027 的慢度和球谐度三个界限均设为零时可自动估计，需针对新网格检查[截断与收敛性](qssp2027-derivation.md)。

先在共同物理时间段内比较波形，再提取相对 P 到时的时间窗。反复合成时，可从对应库的读取模块调用 `GridGFCache` 和 `synthesize_from_cache`。重建库后应重新创建缓存。
