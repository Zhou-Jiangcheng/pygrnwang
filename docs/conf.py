"""Build directly from source without invoking package build hooks."""
from pathlib import Path
import os
import sys
import tomllib

from docutils import nodes

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLBACKEND", "Agg")
metadata = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
project = "pygrnwang"
author = "Jiangcheng Zhou"
copyright = "2026, Jiangcheng Zhou"
release = metadata["version"]
version = release
language = "en"
root_doc = "index"
extensions = [
    "myst_parser", "sphinx.ext.autodoc", "sphinx.ext.autosummary",
    "sphinx.ext.napoleon", "sphinx.ext.mathjax", "sphinx.ext.viewcode",
    "sphinx.ext.githubpages", "sphinx_design", "sphinx_copybutton",
]
myst_enable_extensions = ["colon_fence", "dollarmath", "amsmath", "deflist"]
myst_heading_anchors = 3
exclude_patterns = ["_build", "zh", "requirements*.txt", "requirements.in", "README.md"]
autosummary_generate = True
autodoc_member_order = "bysource"
autodoc_typehints = "description"
napoleon_numpy_docstring = True
napoleon_google_docstring = False
napoleon_use_param = True
napoleon_use_rtype = False
html_theme = "sphinx_rtd_theme"
html_title = f"pygrnwang {release}"
html_short_title = "pygrnwang"
html_baseurl = "https://zhou-jiangcheng.github.io/pygrnwang/"
templates_path = [str(ROOT / "docs" / "_templates")]
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_theme_options = {
    "collapse_navigation": True,
    "sticky_navigation": False,
    "navigation_depth": 4,
    "includehidden": True,
    "titles_only": False,
    "prev_next_buttons_location": "bottom",
    "style_external_links": False,
    # This site serves its own language links at the root and under zh/.
    "language_selector": False,
    "version_selector": False,
}
# Preserve the reader's topic when switching manuals, including offline.
PAGE_PAIRS = {
    name: name for name in (
        "index", "installation", "first-library", "quickstart", "conventions", "cli",
        "validation", "development", "references", "search", "genindex",
    )
}
PAGE_PAIRS.update({
    "backends/index": "backends",
    "backends/qseis2025-multidepth": "qseis2025-multidepth",
    "backends/qseis2027-derivation": "qseis2027-derivation",
    "backends/qssp2027-derivation": "qssp2027-derivation",
    "backends/edgrn_edcmp": "edgrn-edcmp",
    "guides/index": "guides",
    "api/index": "api",
    "changelog": "changes",
})
for backend in ("qseis06", "qseis2025", "spgrn2012", "spgrn2020", "qssp2020", "qseis2027", "qssp2027"):
    PAGE_PAIRS[f"backends/{backend}"] = backend
for guide in (
    "models", "parallel", "reading", "storage", "taup", "troubleshooting",
    "backend-comparison",
):
    PAGE_PAIRS[f"guides/{guide}"] = guide

html_context = {
    "alternate_pages": {
        **PAGE_PAIRS,
        **{f"api/{page}": "api" for page in (
            "advanced", "builders", "readers", "science", "traveltimes"
        )},
        "guides/backend-comparison-64s": "backend-comparison",
        "guides/backend-comparison-history": "backend-comparison",
    },
}
html_show_sourcelink = False
html_last_updated_fmt = None
linkcheck_anchors = False
linkcheck_timeout = 20
linkcheck_retries = 2


def _backend_guidance(app, what, name, obj, options, lines):
    """Keep migration advice in the rendered API consistent with the manuals."""
    replacements = {
        "QSEIS06 is deprecated. Use QSEIS2025 for new calculations.":
            "QSEIS06 is deprecated. Use QSEIS2027 for new calculations.",
        "SPGRN2012 is deprecated. Use SPGRN2020 for new calculations.":
            "SPGRN2012 is deprecated. Use QSSP2027 for new calculations.",
    }
    for i in range(len(lines)):
        for old, new in replacements.items():
            lines[i] = lines[i].replace(old, new)


def _preserve_math_tags(app, doctree, docname):
    """Keep hand-numbered equations outside Sphinx's automatic split wrapper."""
    if app.builder.format != "html" or app.builder.math_renderer_name != "mathjax":
        return
    opening, closing = app.config.mathjax_display
    for block in doctree.findall(nodes.math_block):
        if block.get("no-wrap", block.get("nowrap")) or block.get("number"):
            continue
        tex = block.astext()
        # Matrix rows also trigger split, where MathJax disallows \tag.
        if r"\tag{" in tex and r"\\" in tex:
            block["no-wrap"] = True
            block[:] = [nodes.Text(opening + tex + closing)]


def setup(app):
    app.connect("doctree-resolved", _preserve_math_tags)
    app.connect("autodoc-process-docstring", _backend_guidance, priority=400)
