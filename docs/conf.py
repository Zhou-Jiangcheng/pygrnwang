"""Build directly from source without invoking package build hooks."""
from pathlib import Path
import tomllib

from docutils import nodes

ROOT = Path(__file__).resolve().parents[1]
metadata = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
project = "pygrnwz"
author = "Zhou Jiangcheng"
copyright = "2026, Zhou Jiangcheng"
release = metadata["version"]
version = release
language = "en"
root_doc = "index"
extensions = [
    "myst_parser", "sphinx.ext.mathjax", "sphinx_design", "sphinx_copybutton",
]
myst_enable_extensions = ["colon_fence", "dollarmath", "amsmath", "deflist"]
myst_heading_anchors = 3
exclude_patterns = ["_build", "zh", "requirements*.txt", "requirements.in", "README.md"]
html_theme = "sphinx_rtd_theme"
html_baseurl = "https://zhou-jiangcheng.github.io/pygrnwz/"
html_title = f"pygrnwz {release}"
html_short_title = "pygrnwz"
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
        "index", "installation", "quickstart", "conventions",
        "validation", "references", "search", "genindex",
    )
}
for chapter in (
    "qseis2027", "qseis2027-derivation", "qssp2027", "qssp2027-derivation",
    "edstat2027", "edstat2027-derivation", "finite-fault",
):
    PAGE_PAIRS[f"backends/{chapter}"] = chapter
for guide in (
    "models", "parallel", "reading", "storage", "taup", "troubleshooting",
    "backend-comparison",
):
    PAGE_PAIRS[f"guides/{guide}"] = guide

# Keep bookmarks working without indexing the former chapters as separate pages.
REDIRECTS = {
    "first-library": "quickstart.html",
    "backends/edstat2027-kernels": "edstat2027-derivation.html#edstat-kernels",
    "backends/edstat2027-shear": "edstat2027-derivation.html#edstat-shear",
}
html_additional_pages = {page: "redirect.html" for page in REDIRECTS}
html_context = {"alternate_pages": PAGE_PAIRS, "redirects": REDIRECTS}
html_show_sourcelink = False
html_last_updated_fmt = None
linkcheck_anchors = False
linkcheck_timeout = 20
linkcheck_retries = 2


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
