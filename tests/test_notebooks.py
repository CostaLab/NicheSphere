"""Static checks of the tutorial notebooks.

The tutorials need large datasets, so they are not executed here. These checks
catch the problems that broke them before: code that no longer parses, names
used without being defined or imported, calls to functions that no longer
exist, and patterns from the old coloc API.
"""
import ast
import json
import re
from pathlib import Path

import pytest

import nichesphere

NOTEBOOKS = sorted((Path(__file__).parents[1] / "docs" / "notebooks").glob("*.ipynb"))

# Code written for getColocProbs' old output (ct x ct blocks + 'sample' column).
OLD_API = [
    r"reshapeColoc\(\s*CTcoloc\s*=\s*CTcolocalizationP",
    r"CTcolocalizationP\.columns\[:-1\]",
]


def _code_cells(path):
    nb = json.loads(path.read_text(encoding="utf-8"))
    for i, cell in enumerate(nb["cells"]):
        if cell["cell_type"] == "code":
            yield i, "".join(cell["source"])


def _strip_magics(src):
    return "\n".join(
        "" if line.lstrip().startswith(("%", "!")) else line for line in src.splitlines()
    )


@pytest.mark.parametrize("path", NOTEBOOKS, ids=lambda p: p.stem)
def test_code_cells_parse(path):
    for i, src in _code_cells(path):
        try:
            ast.parse(_strip_magics(src))
        except SyntaxError as exc:
            pytest.fail(f"{path.name} cell {i}: {exc}")


@pytest.mark.parametrize("path", NOTEBOOKS, ids=lambda p: p.stem)
def test_no_old_coloc_api(path):
    for i, src in _code_cells(path):
        for pattern in OLD_API:
            assert not re.search(pattern, src), f"{path.name} cell {i} uses {pattern!r}"


@pytest.mark.parametrize("path", NOTEBOOKS, ids=lambda p: p.stem)
def test_referenced_functions_exist(path):
    for i, src in _code_cells(path):
        for module, name in re.findall(r"nichesphere\.(\w+)\.(\w+)", src):
            mod = getattr(nichesphere, module, None)
            assert mod is not None, f"{path.name} cell {i}: no module nichesphere.{module}"
            assert hasattr(mod, name), f"{path.name} cell {i}: nichesphere.{module}.{name} missing"


@pytest.mark.parametrize("path", NOTEBOOKS, ids=lambda p: p.stem)
def test_no_undefined_names(path):
    """Run top to bottom, every name a cell uses is defined by an earlier cell
    (e.g. an ``import os`` that was missing)."""
    api = pytest.importorskip("pyflakes.api")
    reporter_mod = pytest.importorskip("pyflakes.reporter")
    import io

    code = "\n\n".join(_strip_magics(src) for _, src in _code_cells(path))
    out = io.StringIO()
    api.check(code, path.name, reporter_mod.Reporter(out, out))
    undefined = [line for line in out.getvalue().splitlines() if "undefined name" in line]
    assert not undefined, "\n".join(undefined)
