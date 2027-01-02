"""Candidates of an optimization in several threads of Julia."""

import subprocess
import sys

# (in a process of its own: the number of Julia threads is set at the start)
CODE = """
import numpy as np
import scibmad as sb

sb.init(threads=4)
assert int(sb.julia.seval("Threads.nthreads()")) == 4
calls = [0]


def strength(c):  # (a Python function that Julia calls: this must not happen in one of Julia's threads)
    calls[0] += 1
    return float(np.interp(float(c.k), [0, 1], [0, 1]))


for kn1 in (sb.DefExpr(lambda c: c.k), sb.DefExpr(strength)):
    c = sb.Context(k=0.36)
    ring = sb.Beamline([sb.Quadrupole(Kn1=kn1, L=0.5), sb.Drift(L=1.0), sb.Quadrupole(Kn1=-0.35, L=0.5), sb.Drift(L=1.0)],
                       species_ref=sb.Species("electron"), E_ref=5e9, context=c)
    tw = sb.lz_twiss(ring, rf_on=False)
    prob = sb.OptimizeProblem(vary=[sb.Knob(c, "k", lower=0.2, upper=0.5)], minimize=[tw.q1])
    X = np.linspace(0.33, 0.38, 20).reshape(-1, 1)
    F = np.asarray(sb.value(prob, X)[0])[:, 0]
    assert len(set(F)) == 20
    assert list(F) == [float(np.asarray(sb.value(prob, x)[0])[0]) for x in X]
    assert float(c.k) == 0.36
assert calls[0] > 20
print("ok")
"""


def test_candidates_in_julia_threads():
    r = subprocess.run([sys.executable, "-c", CODE], capture_output=True, text=True, timeout=600)
    assert r.stdout.strip() == "ok", r.stderr
