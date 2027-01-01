# 检查安装环境

## 确认导入的包和函数参数

在运行计算的 Python 环境中执行以下代码。如果脚本提示参数名无效，
请将实际导入的函数签名与[读取接口](api.md)和[参数说明](parameters.md)对照。

```python
from inspect import signature

import pygrnwang
from pygrnwang.read_syn import read_syn

print(pygrnwang.__version__, pygrnwang.__file__)
print(signature(read_syn))
```

如果路径指向旧版本，请激活目标环境，离开旧源码目录后重新检查。
编译器和可执行文件的路径设置见[安装说明](installation.md)。

## 检查求解器和计算结果

按 [QSEIS2027 应力或 QSSP2027 位移算例](first-library.md)在空目录中建立一个小型库。
检查求解器日志，核对深度、距离、时间轴和分量顺序。确认所有采样值均为有限数，
并检查示例震源产生的波形是否非零。

如果建库中断，请先查找求解器日志中的第一条报错，再参阅[故障排查](troubleshooting.md)。
更换地球模型或频带后，按 [QSEIS2027](qseis2027.md) 或 [QSSP2027](qssp2027.md)
手册中的方法检查收敛性。
