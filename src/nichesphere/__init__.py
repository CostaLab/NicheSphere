from importlib.metadata import PackageNotFoundError, version as _version

try:  # single source of truth: the version in pyproject.toml
    __version__ = _version("NicheSphere")
except PackageNotFoundError:  # running from a source tree without installing
    __version__ = "unknown"
__author__ = 'Mayra Ruiz, James Nagai'
__credits__ = 'Institute for Computational Genomics'

from . import tl
from . import coloc
from . import comm
from . import niche_stats
from . import sankey_plot
from . import database

from .database import load_DB
#from . import pl
