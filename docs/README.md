# pygrnwz manuals

[English manual](index.md) · [中文手册](zh/index.md)

Build both languages from the repository root with Python 3.11 or later. Sphinx reads the package version from `pyproject.toml`. The manual uses the bundled examples, model and comparison data and can be built without compiling the solvers.

```console
python -m pip install -r docs/requirements.txt
python -m sphinx -W -b html -d build/docs/cache-en docs build/docs/html
python -m sphinx -W -b html -d build/docs/cache-zh docs/zh build/docs/html/zh
```

Open `build/docs/html/index.html` or `build/docs/html/zh/index.html`. Keep both directories together for the language switcher. MathJax requires network access to render formulas in a browser.
