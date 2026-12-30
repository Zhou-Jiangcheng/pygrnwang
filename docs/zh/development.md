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

先构建英文版，再构建中文版。中文版使用英文版生成的接口索引，两个站点各有独立的目录和搜索。
打开[中文手册首页](http://127.0.0.1:8000/zh/index.html)。按 Ctrl+C 停止预览。
文档构建直接导入本地源码，读取已有示例图，不编译 Fortran 或启动建库任务。

## 检查接口说明

新增或修改参数时，在英文函数文档字符串中说明单位、缺省行为、返回形状、
副作用和异常。同步核对中英文指南、示例、`docs/api/public-api.json`
和[中文接口表](api.md)。数值行为发生变化时，用已知输入补充回归测试，
并说明已有数据是否需要重新生成。
