# pygrnwang manuals / 使用手册

[English manual](https://zhou-jiangcheng.github.io/pygrnwang/) · [中文手册](https://zhou-jiangcheng.github.io/pygrnwang/zh/)

Start with the [installation guide](https://zhou-jiangcheng.github.io/pygrnwang/installation.html).
The [first library examples](https://zhou-jiangcheng.github.io/pygrnwang/first-library.html)
show how to build and read QSEIS2027 stress and QSSP2027 displacement libraries.

请先阅读[安装说明](https://zhou-jiangcheng.github.io/pygrnwang/zh/installation.html)，
再按[建库与读取示例](https://zhou-jiangcheng.github.io/pygrnwang/zh/first-library.html)
计算 QSEIS2027 应力和 QSSP2027 位移。

## Read the manuals offline / 离线阅读

Run these commands from the repository root in a separate Python 3.12 environment.
Build the English manual first so the Chinese manual can link to the API reference.

在单独的 Python 3.12 环境中，从仓库根目录依次执行下列命令。
请先构建英文手册，供中文手册解析 API 链接。

```bash
python -m pip install -r docs/requirements.txt
python -m sphinx -b html -W --keep-going docs docs/_build/html
python -m sphinx -b html -W --keep-going docs/zh docs/_build/html/zh
python -m http.server 8000 --bind 127.0.0.1 --directory docs/_build/html
```

Once the server starts, open `http://127.0.0.1:8000/` for English or
`http://127.0.0.1:8000/zh/` for Chinese. Press Ctrl+C to stop the server.

启动本地服务器后，在浏览器中打开 `http://127.0.0.1:8000/` 阅读英文手册，
或打开 `http://127.0.0.1:8000/zh/` 阅读中文手册。按 Ctrl+C 停止服务。
