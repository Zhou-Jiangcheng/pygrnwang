# Documentation development

[English manual](https://zhou-jiangcheng.github.io/pygrnwang/) · [中文手册](https://zhou-jiangcheng.github.io/pygrnwang/zh/)

Both manuals use Sphinx, MyST Markdown, the [Read the Docs theme](https://github.com/readthedocs/sphinx_rtd_theme),
Sphinx Design and sphinx-copybutton.
The English root and Chinese `zh/` tree share styles and a breadcrumb language switch.
Add paired pages to `PAGE_PAIRS` in `conf.py`. Build English first so the Chinese API links can use its local inventory.

The two `first-library.md` pages include the examples between the `examples-start`
and `examples-end` markers in [README.md](../README.md) and [README.zh-CN.md](../README.zh-CN.md).
Edit the examples there and keep the Python blocks identical in both languages.

Use Python 3.12 and install `docs/requirements.txt` in an isolated environment.
Run these checks and builds from the repository root.

    python docs/api/check_coverage.py
    python -m sphinx -b html -W --keep-going docs docs/_build/html
    python -m sphinx -b html -W --keep-going docs/zh docs/_build/html/zh
    python -m http.server 8000 --directory docs/_build/html

See the [development guide](https://zhou-jiangcheng.github.io/pygrnwang/development.html) for dependency updates and API checks.
Sphinx imports the package from source and uses the saved tutorial figures.
Building the manuals does not invoke `setup.py`, compile Fortran, start a JVM or run the examples.
