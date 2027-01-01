# pygrnwz manuals

[English manual](https://zhou-jiangcheng.github.io/pygrnwz/) · [中文手册](https://zhou-jiangcheng.github.io/pygrnwz/zh/)

Read the Markdown sources in [English](index.md) or [简体中文](zh/index.md). The online manuals render the equations, figures and cross-references.

Build both languages from the repository root with Python 3.11 or later. Sphinx reads the package version from `pyproject.toml`. The manual uses the bundled examples, model and comparison data and can be built without compiling the solvers.

```console
python -m pip install -r docs/requirements.txt
python -m sphinx -W -b html -d build/docs/cache-en docs build/docs/html
python -m sphinx -W -b html -d build/docs/cache-zh docs/zh build/docs/html/zh
```

Open `build/docs/html/index.html` or `build/docs/html/zh/index.html`. Keep both directories together for the language switcher. MathJax requires network access to render formulas in a browser.
