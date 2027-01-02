"""The version strings of the package agree with each other and with SciBmad.jl in julia/ (the
Release workflow checks them again when it publishes): pyscibmad never lags behind SciBmad.jl, so
that the release of SciBmad.jl publishes it. Julia is not started."""

import json
import re
from pathlib import Path

from scibmad import __version__
from scibmad import _runtime as rt

ROOT = Path(__file__).parents[1]
HELP = "See docs/src/developers.md, \"Making a Release\"."


def test_versions():
    julia = re.search(r'^version = "([^"]*)"',
                      (ROOT.parent / "julia" / "Project.toml").read_text(), re.M)[1]
    assert julia == rt.SCIBMAD_VERSION, (
        f"SciBmad.jl is {julia} (julia/Project.toml), but python/ is made for "
        f"{rt.SCIBMAD_VERSION}. pyscibmad must be updated with SciBmad.jl: set {julia} in "
        "python/src/scibmad/_version.py, python/conda/recipe.yaml (version), "
        "python/src/scibmad/juliapkg.json and python/src/scibmad/_runtime.py (SCIBMAD_VERSION, "
        f"with SCIBMAD_BUILD = 0). {HELP}")
    juliapkg = json.loads((ROOT / "src" / "scibmad" / "juliapkg.json").read_text())
    assert juliapkg["packages"]["SciBmad"]["version"] == "=" + rt.SCIBMAD_VERSION, (
        f"python/src/scibmad/juliapkg.json must have SciBmad \"={rt.SCIBMAD_VERSION}\" "
        f"(SCIBMAD_VERSION in _runtime.py). {HELP}")
    recipe = re.search(r'^  version: "([^"]*)"',
                       (ROOT / "conda" / "recipe.yaml").read_text(), re.M)[1]
    assert recipe == __version__, (
        f"python/conda/recipe.yaml has version {recipe}, python/src/scibmad/_version.py "
        f"{__version__}: they must be the same. {HELP}")
    assert re.fullmatch(re.escape(rt.SCIBMAD_VERSION) + r"(\.post[1-9][0-9]*)?", __version__), (
        f"pyscibmad's version {__version__} (python/src/scibmad/_version.py) must be "
        f"{rt.SCIBMAD_VERSION} (SCIBMAD_VERSION) or {rt.SCIBMAD_VERSION}.postN. {HELP}")
    minor = tuple(int(n) for n in rt.SCIBMAD_VERSION.split(".")[:2])
    lower, upper = rt.SUPPORTED
    assert lower <= minor < upper, f"SUPPORTED in _runtime.py does not contain SciBmad {julia}. {HELP}"
    dependency = re.search(r"- scibmad (.*)", (ROOT / "conda" / "recipe.yaml").read_text())[1]
    assert dependency == ">={}.{},<{}.{}".format(*lower, *upper), (
        f"python/conda/recipe.yaml needs scibmad {dependency}, SUPPORTED in _runtime.py is {rt.SUPPORTED}. {HELP}")
    assert isinstance(rt.SCIBMAD_BUILD, int) and rt.SCIBMAD_BUILD >= 0, (
        "SCIBMAD_BUILD in python/src/scibmad/_runtime.py must be a whole number >= 0")
    # pyscibmad X (not X.postN) is published with SciBmad.jl X, when only build 0 exists
    if __version__ == rt.SCIBMAD_VERSION:
        assert rt.SCIBMAD_BUILD == 0, (
            f"pyscibmad {__version__} is the release made with SciBmad.jl {__version__}, which "
            "publishes the distribution's build 0: set SCIBMAD_BUILD = 0 in "
            "python/src/scibmad/_runtime.py (or, for a later release needing a rebuilt "
            f"distribution, version {__version__}.postN). {HELP}")
