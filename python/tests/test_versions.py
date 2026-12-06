"""The version strings of the package agree with each other (the Release workflow checks them
again when it publishes). Julia is not started."""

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
