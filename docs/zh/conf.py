"""Build the Chinese manual with its own homepage, navigation and search."""
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from conf import *  # Share the theme and project version with the English manual.

language = "zh_CN"
html_search_language = "zh"
html_baseurl += "zh/"
html_static_path = ["../_static"]
html_theme_options = {
    **html_theme_options,
    "announcement": f"pygrnwang 中文手册 · {release}",
    "search_bar_text": "搜索中文手册",
    "header_dropdown_text": "更多",
    "icon_links_label": "相关链接",
}
html_context = {
    **html_context,
    "doc_path": "docs/zh",
    "alternate_pages": {zh: en for en, zh in PAGE_PAIRS.items()} | {"parameters": "api/index"},
}

# Read signatures from the local English inventory, without a network request.
extensions = [*extensions, "sphinx.ext.intersphinx"]
myst_enable_extensions = [*myst_enable_extensions, "attrs_inline"]


def _use_local_api(app, config):
    inventory = app.outdir.parent / "objects.inv"
    config.intersphinx_mapping = {"en": ("..", str(inventory))}


def _link_english_pages(app, docname, source):
    # Keep sibling Markdown links usable both on GitHub and in the two HTML trees.
    source[0] = re.sub(
        r"\]\((\.\./[\w/-]+)\.md(#[\w-]+)?\)",
        r"](\1.html\2){.external}",
        source[0],
    )


def setup(app):
    app.connect("config-inited", _use_local_api, priority=100)
    app.connect("source-read", _link_english_pages)
