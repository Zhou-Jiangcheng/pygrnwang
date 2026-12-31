# 本地检查与文档预览

## 验证安装

在仓库根目录、已激活的 Python 环境中运行下列命令。需要 Fortran 编译器和
JDK 才能覆盖原生程序和 Java 接口。检查第二份 TauP.jar 的用例只在安装包环境运行。

```bash
python -m unittest discover -s tests -v
python docs/api/check_coverage.py
```

单元测试核对时间采样、震源、模型、格式和走时等约定。对新的研究参数，
还应在小网格上检查输出单位、非有限值、极性、到时和频带。多节点 MPI
需要在实际集群中验证。参见[算例验证](validation.md)。

## 在浏览器中阅读本地文档

建议使用单独的 Python 3.12 环境，从仓库根目录运行以下命令。

```bash
python -m pip install -r docs/requirements.txt
python -m sphinx -b html -W --keep-going docs docs/_build/html
python -m sphinx -b html -W --keep-going docs/zh docs/_build/html/zh
python -m http.server 8000 --bind 127.0.0.1 --directory docs/_build/html
```

请按顺序运行两条 `sphinx` 命令，确保中文手册中的函数链接指向本地接口参考。
打开[中文手册首页](http://127.0.0.1:8000/zh/index.html)，按 Ctrl+C 停止预览。
预览使用已有示例图。如需验证本机能否完成计算，请运行 [QSEIS2027](qseis2027.md) 或 [QSSP2027](qssp2027.md) 算例。

## 核对已安装版本的接口

如果脚本提示参数名无效，先在运行脚本的环境中确认包的版本、导入路径和函数签名。

```python
from inspect import signature

import pygrnwang
from pygrnwang.read_syn import read_syn

print(pygrnwang.__version__, pygrnwang.__file__)
print(signature(read_syn))
```

对照[接口表](api.md)和[参数说明](parameters.md)，核实脚本使用的参数是否适用于这个版本。
