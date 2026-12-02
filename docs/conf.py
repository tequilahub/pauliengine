"""Sphinx configuration for the PauliEngine documentation.

Build (from the repo root, with pauliengine installed and the docs group):

    pip install . --group docs        # or: pip install sphinx breathe furo
    sphinx-build -b html docs docs/_build/html

The Python API is read from the installed ``pauliengine`` package (docstrings of
the nanobind bindings and the Python wrappers). The C++ API is read from the
headers via Doxygen XML, rendered by Breathe; Doxygen runs automatically when it
is on PATH, otherwise the C++ pages are skipped with a warning.
"""

from __future__ import annotations

import shutil
import subprocess
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

DOCS_DIR = Path(__file__).resolve().parent
DOXYGEN_XML = DOCS_DIR / "_build" / "doxygen" / "xml"

# -- Project -------------------------------------------------------------------

project = "PauliEngine"
author = "PauliEngine developers"
copyright = "PauliEngine developers"
try:
    release = version("pauliengine")
except PackageNotFoundError:
    release = "unknown"
version = ".".join(release.split(".")[:2])

# -- General -------------------------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "breathe",
]

exclude_patterns = ["_build"]

autodoc_default_options = {
    "members": True,
    "undoc-members": True,
    "special-members": "__init__, __mul__, __add__, __sub__, __eq__, __hash__, __contains__, __len__",
    "show-inheritance": False,
    # old name of to_pauli_string_sum, kept as an alias (see python_api.rst)
    "exclude-members": "to_qubit_hamiltonian",
}
autodoc_member_order = "groupwise"
autodoc_typehints = "description"

# -- C++ API (Doxygen XML via Breathe) -------------------------------------------


def _run_doxygen() -> bool:
    if shutil.which("doxygen") is None:
        print("warning: doxygen not found on PATH, skipping the C++ API reference")
        return False
    (DOCS_DIR / "_build" / "doxygen").mkdir(parents=True, exist_ok=True)
    subprocess.run(["doxygen", "Doxyfile"], cwd=DOCS_DIR, check=True)
    return True


HAVE_CPP_API = _run_doxygen()
breathe_projects = {"pauliengine": str(DOXYGEN_XML)}
breathe_default_project = "pauliengine"
breathe_default_members = ("members", "undoc-members")
if not HAVE_CPP_API:
    exclude_patterns.append("cpp_api.rst")

# -- HTML ------------------------------------------------------------------------

try:
    import furo  # noqa: F401

    html_theme = "furo"
except ImportError:
    html_theme = "alabaster"
html_title = f"PauliEngine {release}"

# Logos from the PauliEngine logo kit. The sidebar is narrower than 270 px, where the
# Pauli letters in the mark would be too small to read, so it shows the adaptive
# lockup (letters only when there is room); the favicon follows the browser's dark mode.
html_static_path = ["_static"]
html_favicon = "_static/favicon.svg"
if html_theme == "furo":
    html_theme_options = {
        "light_logo": "pauliengine-lockup-adaptive-color.svg",
        "dark_logo": "pauliengine-lockup-adaptive-reverse.svg",
        "sidebar_hide_name": True,     # the lockup already reads "PauliEngine"
    }
else:
    html_logo = "_static/pauliengine-lockup-adaptive-color.svg"


# Arithmetic.h has several operator templates that differ only in their requires
# clause, which Sphinx's C++ domain does not compare, so it reports them as duplicate
# declarations. They are not; this drops exactly that message (Sphinx gives it no
# warning type that suppress_warnings could name).
class _NotDuplicateOverloads:
    def filter(self, record) -> bool:
        return "Duplicate C++ declaration" not in record.getMessage()


def setup(app):
    import logging

    for name in ("sphinx.sphinx.domains.cpp", "sphinx.sphinx.domains.cpp._symbol"):
        logging.getLogger(name).addFilter(_NotDuplicateOverloads())
