"""Sphinx configuration for the photozpy documentation."""

from importlib.metadata import version as installed_version
from posixpath import dirname, relpath

from docutils import nodes

project = "photozpy"
author = "Yong Sheng"
release = installed_version(project)
version = release

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "myst_parser",
    "nbsphinx",
]

include_patterns = [
    "index.rst",
    "install.rst",
    "workflows.rst",
    "api/*.rst",
    "tutorials/index.rst",
    "tutorials/Artifacts.md",
    "tutorials/FWHM.md",
    "tutorials/HeaderCorrection.md",
    "tutorials/Photometry.md",
    "tutorials/PlateSolving.md",
    "tutorials/Reduction.md",
    "tutorials/Registration.md",
    "tutorials/Sources.md",
    "tutorials/FilterMagnitude.ipynb",
    "tutorials/Light_Curve_Analysis_Pipeline.ipynb",
    "tutorials/ObservationField_and_SourceInfo.ipynb",
    "tutorials/Photometry_Pipeline.ipynb",
    "tutorials/Telescope.ipynb",
    "standar_stars/standard_star_searching.ipynb",
    "swift_uvot_photometry/swift_uvot_photometry.ipynb",
]
exclude_patterns = ["_build", "**/.ipynb_checkpoints", "**/.DS_Store"]

html_theme = "sphinx_rtd_theme"
html_theme_options = {"navigation_depth": 2, "titles_only": True}
html_static_path = ["_static"]
html_css_files = ["languages.css"]
html_show_sourcelink = False
html_copy_source = False
templates_path = ["_templates"]
autodoc_member_order = "bysource"
toc_object_entries = False
myst_enable_extensions = ["dollarmath"]
myst_heading_anchors = 3
nbsphinx_execute = "never"
nbsphinx_widgets_path = ""
# Give each rendered notebook one document title above its original headings.
nbsphinx_prolog = """
{% set filename = env.docname.rsplit('/', 1)[-1] %}
{% set title = filename.replace('_', ' ') %}
{{ '=' * title|length }}
{{ title }}
{{ '=' * title|length }}

:download:`{{ filename }}.ipynb`

"""
locale_dirs = ["locales/"]
gettext_compact = False
language = "en"


def html_page_context(app, pagename, templatename, context, doctree):
    """Set language links and expose class sections in the API sidebar."""
    chinese = app.config.language == "zh_CN"
    page = f"{pagename}.html"
    parent = dirname(("zh_CN/" if chinese else "") + page) or "."
    context["documentation_language"] = app.config.language
    context["english_url"] = relpath(page, parent)
    context["chinese_url"] = relpath("zh_CN/" + page, parent)
    if pagename.startswith("api/"):
        context["theme_navigation_depth"] = 3
        context["theme_titles_only"] = False


def nest_notebook_sections(app, doctree):
    """Put the notebook chapters under the web page title before TOC collection."""
    if not doctree["source"].endswith(".ipynb"):
        return
    title_section = next(node for node in doctree if isinstance(node, nodes.section))
    after_title = doctree.index(title_section) + 1
    chapters = doctree[after_title:]
    del doctree[after_title:]
    title_section.extend(chapters)


def setup(app):
    """Register notebook navigation and the sidebar language links."""
    app.connect("doctree-read", nest_notebook_sections, priority=100)
    app.connect("html-page-context", html_page_context)
