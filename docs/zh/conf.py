"""Build the Chinese manual with its own homepage, navigation and search."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from conf import *  # Share the theme and project version with the English manual.

language = "zh_CN"
html_baseurl = "https://zhou-jiangcheng.github.io/pygrnwz/zh/"
html_search_language = "zh"
html_static_path = ["../_static"]
# All Chinese chapters share one directory.
redirects = {page.removeprefix("backends/"): url for page, url in REDIRECTS.items()}
html_additional_pages = {page: "redirect.html" for page in redirects}
html_context = {
    "redirects": redirects,
    "alternate_pages": {zh: en for en, zh in PAGE_PAIRS.items()},
}
