"""The version strings of the package agree with each other and with SciBmad.jl in julia/ (the
Release workflow checks them again when it publishes): pyscibmad never lags behind SciBmad.jl, so
that the release of SciBmad.jl publishes it. Julia is not started."""

import json
import re
from pathlib import Path

from scibmad import __version__
from scibmad import _runtime as rt

ROOT = Path(__file__).parents[1]


def test_versions():
    recipe = (ROOT / "conda" / "recipe.yaml").read_text()
    assert re.search(r'^  version: "([^"]*)"', recipe, re.M)[1] == __version__
    juliapkg = json.loads((ROOT / "src" / "scibmad" / "juliapkg.json").read_text())
    assert juliapkg["packages"]["SciBmad"]["version"] == "=" + rt.SCIBMAD_VERSION
    # pyscibmad is SCIBMAD_VERSION, or a later release made for it
    assert re.fullmatch(re.escape(rt.SCIBMAD_VERSION) + r"(\.post[1-9][0-9]*)?", __version__)
    assert isinstance(rt.SCIBMAD_BUILD, int) and rt.SCIBMAD_BUILD >= 0
    # The version of SciBmad.jl in this repository (a new one needs python/ updated with it)
    project = (ROOT.parent / "julia" / "Project.toml").read_text()
    assert re.search(r'^version = "([^"]*)"', project, re.M)[1] == rt.SCIBMAD_VERSION
    # pyscibmad X (not X.postN) is published with SciBmad.jl X, with the distribution's build 0
    if __version__ == rt.SCIBMAD_VERSION:
        assert rt.SCIBMAD_BUILD == 0
