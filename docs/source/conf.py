"""Configuration of the Sphinx documentation of udkm3Dsim, following udkm1Dsim."""

from datetime import datetime
from pathlib import Path

from myst_sphinx_gallery import GalleryConfig, ThumbnailConfig
from pybtex.plugin import register_plugin
from pybtex.style.formatting.unsrt import Style as UnsrtStyle
from pybtex.style.names.plain import NameStyle as PlainNameStyle
from pybtex.style.template import field, first_of, href, join, optional, sentence, tag

import udkm3Dsim

# -- Project information -----------------------------------------------------

project = "udkm3Dsim"
copyright = f"2026-{datetime.now().year:d}, Daniel Schick"
author = "Daniel Schick"
version = udkm3Dsim.__version__
release = version

# -- General configuration ---------------------------------------------------

needs_sphinx = "5.0"
extensions = [
    "sphinx.ext.mathjax",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.intersphinx",
    "sphinx.ext.viewcode",
    "myst_nb",
    "sphinxcontrib.bibtex",
    "sphinx_copybutton",
    "sphinx_design",
    "myst_sphinx_gallery",
]

root = Path(__file__).parent

# The notebooks in examples/ are rendered with their stored outputs as a gallery.
myst_sphinx_gallery_config = GalleryConfig(
    examples_dirs="../../examples",
    gallery_dirs="examples",
    root_dir=root,
    base_gallery=True,  # the notebooks are directly in examples/ without sections
    notebook_thumbnail_strategy="code",
    thumbnail_strategy="last",
    thumbnail_config=ThumbnailConfig(
        ref_size=(900, 900),
        operation="pad",
        operation_kwargs={"color": "white"},
        quality_static=100,
    ),
)


def _copy_example_images():
    """Copy the images of the examples next to the notebooks of the gallery, which copies only
    the notebooks themselves."""
    import shutil

    target = root / "examples"
    target.mkdir(exist_ok=True)
    for image in sorted((root / "../../examples").resolve().glob("*")):
        if image.suffix.lower() in (".svg", ".png"):
            shutil.copy2(image, target / image.name)


_copy_example_images()

templates_path = ["_templates"]
source_suffix = [".rst", ".md", ".ipynb"]
master_doc = "index"
language = "en"
exclude_patterns = ["_build", "**.ipynb_checkpoints"]
pygments_style = "sphinx"
suppress_warnings = ["myst.mathjax", "bibtex.duplicate_label"]

myst_enable_extensions = ["amsmath", "colon_fence", "deflist", "dollarmath", "html_image"]

# the notebooks are stored with their outputs and are not executed by the build
nb_execution_mode = "off"

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable", None),
    "udkm1Dsim": ("https://udkm1dsim.readthedocs.io/en/latest", None),
}

# -- Bibliography ------------------------------------------------------------


class InitialNameStyle(PlainNameStyle):
    def format(self, person, abbr=True):
        return super().format(person, abbr=True)


class udkm3DsimStyle(UnsrtStyle):
    """Authors, title, and the journal reference linked to the DOI, as in udkm1Dsim."""

    default_name_style = InitialNameStyle

    def get_article_template(self, e):
        reference = join[
            field("journal"),
            tag("b")[optional[" ", field("volume")]],
            optional[", ", field("pages")],
            optional[" (", field("year"), ")"],
        ]
        link = href[join["https://doi.org/", field("doi")], reference]
        doi = first_of[optional[link], reference]
        title = tag("em")[sentence[field("title")]]
        return join[sentence[self.format_names("author")], " ", title, " ", sentence[doi]]


register_plugin("pybtex.style.formatting", "udkm3DsimStyle", udkm3DsimStyle)

bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "udkm3DsimStyle"

# -- HTML output -------------------------------------------------------------

html_title = "udkm3Dsim " + version
html_theme = "sphinx_book_theme"
html_static_path = ["_static"]
# Fira Sans and Fira Mono from _static/fonts and the styling of the notebook outputs
html_css_files = ["custom.css"]
html_theme_options = {
    "home_page_in_toc": False,
    "show_navbar_depth": 1,
    "max_navbar_depth": 3,
    "show_toc_level": 1,
    "repository_url": "https://github.com/dschick/udkm3Dsim",
    "repository_branch": "main",
    "use_repository_button": True,
    "use_edit_page_button": True,
    "use_issues_button": True,
    "path_to_docs": "docs/source",
}
html_context = {"default_mode": "light"}
htmlhelp_basename = "udkm3Dsimdoc"

# -- Autodoc and Napoleon ----------------------------------------------------

autodoc_default_options = {"member-order": "bysource"}
autodoc_typehints = "none"

napoleon_google_docstring = True
napoleon_numpy_docstring = False
napoleon_include_init_with_doc = False
napoleon_use_admonition_for_notes = True
napoleon_use_admonition_for_references = True
napoleon_use_ivar = True
napoleon_use_param = True
napoleon_use_rtype = False
napoleon_use_keyword = True
