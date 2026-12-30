"""SciBmad called from several Python threads."""

import subprocess
import sys

# (in a process of its own, which can be ended if it hangs: when Julia's garbage collector waits for a Python thread)
CODE = """
import threading
import scibmad as sb

qf = sb.Quadrupole(Kn1=0.36, L=0.5)
qd = sb.Quadrupole(Kn1=-0.35, L=0.5)
d = sb.Drift(L=1.0)
bl = sb.Beamline([qf, d, qd, d], species_ref=sb.Species("electron"), E_ref=5e9)


def q1(k):
    with sb.withvalues(qf, Kn1=k):
        return float(sb.twiss(bl, rf_on=False).q1)


ks = [0.33 + 0.002*i for i in range(10)]
serial = [q1(k) for k in ks]
assert len(set(serial)) == len(ks)
results = {}


def work(j):
    out = []
    for _ in range(5):
        sb.julia.seval("GC.gc(false)")
        out.append([q1(k) for k in ks])
        try:  # (Julia calls back to Python for an error, and Python can then go on with another thread)
            sb.twiss(bl, cols=["nonsense"])
        except Exception:
            out.append("error")
    results[j] = out


threads = [threading.Thread(target=work, args=(j,)) for j in range(4)]
for t in threads:
    t.start()
for t in threads:
    t.join()
assert results == {j: [serial, "error"]*5 for j in range(4)}
assert qf.Kn1 == 0.36

# Optimizations at the same time, from different starting points
tw = sb.lz_twiss(bl, rf_on=False)
goal = q1(0.37)


def optimize(k):
    with sb.withvalues(qf, Kn1=k):
        r = sb.optimize(vary=[sb.Knob(qf, "Kn1")], targets=[tw.q1 == goal], set_knobs=False)
        results[k] = (bool(r.converged), float(r.x[0]))


results.clear()
threads = [threading.Thread(target=optimize, args=(k,)) for k in (0.34, 0.36, 0.38)]
for t in threads:
    t.start()
for t in threads:
    t.join()
assert len(results) == 3 and all(ok and abs(x - 0.37) < 1e-9 for ok, x in results.values())
assert qf.Kn1 == 0.36
print("ok")
"""


def test_python_threads():
    # Each thread has its own values of `withvalues` for the same lattice, at the same time
    r = subprocess.run([sys.executable, "-c", CODE], capture_output=True, text=True, timeout=600)
    assert r.stdout.strip() == "ok", r.stderr
