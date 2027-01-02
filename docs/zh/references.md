# 引用与计算记录

论文或报告应说明所用求解器和模型。仅写 pygrnwz 版本，读者无法判断
是否考虑地球曲率、自引力、衰减，或是否在比较前处理了震源时间函数。

## 按计算方法选文献

| 使用的计算或方法 | 参考文献 |
| --- | --- |
| QSEIS 分层介质格林函数 | Wang (1999). [A simple orthonormalization method for stable and efficient computation of Green's functions](https://doi.org/10.1785/BSSA0890030733). BSSA, 89, 733–741. |
| EDSTAT2027 分层静态形变 | Wang, R., Lorenzo-Martín, F., & Roth, F. (2003). [Computation of deformation induced by earthquakes in a multi-layered elastic crust—FORTRAN programs EDGRN/EDCMP](https://doi.org/10.1016/S0098-3004(02)00111-5). Computers & Geosciences, 29(2), 195–207. |
| 球谐或柱谐展开的收敛与抗混叠 | Wang & Wang (2007). [A fast converging and anti-aliasing algorithm for Green's functions in terms of spherical or cylindrical harmonics](https://doi.org/10.1111/j.1365-246X.2007.03385.x). GJI, 170, 239–248. |
| 球形自引力地球中的合成地震图 | Wang et al. (2017). [Complete synthetic seismograms based on a spherical self-gravitating Earth model with an atmosphere–ocean–mantle–core structure](https://doi.org/10.1093/gji/ggx259). GJI, 210(3), 1739–1764. |
| QSEIS2027 与动态库仑破裂应力计算 | Zhou, J., Wang, R., & Zhang, Y. (2026). [DynCFS: a program for modelling dynamic Coulomb failure stress changes in layered elastic media](https://doi.org/10.1093/gji/ggaf534). *Geophysical Journal International*, 244(3), ggaf534. |

使用 Java TauP 计算走时时，请注明版本和速度模型，参见 Crotwell、Owens 与
Ritsema (1999) 的 *The TauP Toolkit*（Seismological Research Letters, 70, 154–160）
及 [TauP 项目](https://www.seis.sc.edu/TauP/)。使用 ObsPy 时，
按[所用模块的引用建议](https://docs.obspy.org/citations.html)记录版本和方法。

## 让他人能够复算

建议保存以下内容，另附一个能从输入生成主要结果的简短脚本。

- pygrnwz 与后端版本、操作系统、编译器、NumPy、SciPy 和走时计算环境。
- 实际地球模型和来源、Qp/Qs、截取深度、震源与接收深度、距离、方位角。
  [QSEIS2027 与 QSSP2027 的对比](backend-comparison.md)使用包内 AK135-FC 的波速与密度，另设常数 `Qp=600`、`Qs=300`。QSEIS2027 取前 24 个数值行并做地球展平，QSSP2027 使用整个球形地球。
- 震源机制的坐标与分量顺序、地震矩、震源时间函数、源半径。静态计算还应说明面积、
  滑移量和材料参数。区域对比使用 32 s 的矩率脉冲，两种求解器的处理见[震源时间函数](conventions.md)。

- EDSTAT2027 FULL 库保留 `edstat2027.inp`、`edstat2027.json` 和六个 `.npy` 文件，复用独立程序时还需六张文本表。
- 动态库保留原始输入、`green_lib_info.json`、时间窗和采样、频率与慢度上限、球谐度、滤波与重采样、旋转方式和显示单位。区域对比在 300、600、900 km 处截取发震后 0–510 s 的波形。

## 公式与程序对照

- {ref}`EDSTAT2027 <edstat-code>` 用 `edbuild.f` 建立径向表，`edsynth.f` 叠加震源。
- {ref}`QSEIS2027 <qseis-code>` 在 `qswvint.f` 中计算应变和应力核，在 `qsgetinp.f` 中设置输入输出选项。
- {ref}`QSSP2027 <qssp-code>` 用 `qpgrnspec.f` 选择球谐截断度，`qpwvint.f` 进行角向求和，`qpfftinv.f` 写出波形。
