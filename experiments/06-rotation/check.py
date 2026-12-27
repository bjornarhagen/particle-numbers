"""Validate the saved spin tests independently of the time stepper."""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            yield {k: v if k == "kick" else float(v) if v else None for k, v in row.items()}


def histories(name, settings, end):
    groups = defaultdict(list)
    for row in read(name):
        assert all(np.isfinite(x) for k, x in row.items() if x is not None and k != "kick")
        groups[tuple(row[k] for k in settings)].append(row)
    for group in groups.values():
        start = group[0]
        dt = start["dt"]
        step = .2 if name == "straight.csv" else dt
        t = np.array([r["time"] for r in group])
        np.testing.assert_allclose(t, np.arange(round(end/step)+1)*step, atol=1e-10, rtol=0)
        a = dt*start["damping"]/2
        q = np.array([r["q_total"] for r in group])
        expected = q[0]*((1-a)/(1+a))**np.rint(t/dt)
        np.testing.assert_allclose(q, expected, rtol=2e-10, atol=1e-11)
        if start.get("kick","spin") != "spin" or not start["rate"]:
            assert np.all(q == 0)
        else:
            assert q[0]*start["rate"] > 0
        energy = np.array([r["energy"] for r in group])
        assert energy.min() > 0
        if not a:
            assert np.max(abs(energy/energy[0]-1)) < .002
        else:
            assert energy[-1] < energy[0]
    return groups


def straight():
    runs = histories("straight.csv", "h half_width dt g damping rate".split(), 16)
    assert len(runs) == 16
    for (h, width, dt, g, gamma, rate), rows in runs.items():
        assert all(r["u_turns"] == 1 and r["center_v"] > .01 for r in rows)
        if not rate:
            assert all(r["turns_time"] == 0 for r in rows)
            continue
        share = rows[-1]["q_near"]/rows[0]["q_total"]
        target = .052 if g == 0 else .19 if gamma else .753 if rate == 1.2 else .82
        assert abs(share-target) < .005
    for h in (.25, .125):
        pos = runs[h,12,.4*h,4,0,.6]
        neg = runs[h,12,.4*h,4,0,-.6]
        assert len(pos) == len(neg) == 81
        for a, b in zip(pos, neg):
            assert a["center_v"] == b["center_v"] and a["q_near"] == -b["q_near"]
            assert a["turns_time"] == -b["turns_time"]


def rings():
    runs = histories("rings.csv", "h width dt m damping kick rate".split(), 12)
    assert len(runs) == 56
    empty = {}
    for key, rows in runs.items():
        assert abs(rows[0]["radius"]-6) < .002
        for r in rows:
            assert (r["count"] == 1) == (r["radius"] is not None) == (r["q_near"] is not None)
        empty[key] = next(r["time"] for r in rows if r["count"] == 0)
        assert any(r["count"] > 0 and r["time"] > empty[key] for r in rows)
    for m in (0,1):
        for gamma in (0,.1):
            for h in (.25,.125):
                base = (h,20,.4*h,m,gamma)
                rest, spin = base+("rest",0), base+("spin",.6)
                assert empty[spin] < empty[rest] < empty[base+("shrink",.6)]
                assert empty[base+("spin",1.2)] < empty[spin]
                # Test the order while both curves still span many cells.
                for limit in (1,3):
                    def crossing(key):
                        return next(r["time"] for r in runs[key]
                                    if r["radius"] is not None and r["radius"] <= limit)
                    assert crossing(spin) <= crossing(rest)
                energies = [runs[base+(k,.6)][0]["energy"] for k in ("spin","grow","shrink")]
                assert np.ptp(energies) < 1e-8
            for kick, rate in (("rest",0), ("spin",.6)):
                test = (m,gamma,kick,rate)
                coarse = empty[(.25,20,.1)+test]
                assert coarse == empty[(.25,28,.1)+test]
                assert abs(coarse-empty[(.25,20,.05)+test]) < .051
                assert abs(coarse-empty[(.125,20,.05)+test]) < .101
    sizes = list(read("sizes.csv"))
    settings = {(radius,h,kick,rate) for radius in range(4,13,2) for h in (.25,.125)
                for kick,rate in (("rest",0),("spin",.3),("spin",.6),("spin",1.2),
                                  ("grow",.6),("shrink",.6))}
    for r in sizes:
        h, dt = r["h"], r["dt"]
        settings.remove((r["radius"],h,r["kick"],r["rate"]))
        assert dt == .4*h and abs(r["first_empty"]-r["last_present"]-dt) < 1e-9
        if r["radius"] == 6 and r["rate"] != .3:
            assert r["first_empty"] == empty[h,20,dt,1,0,r["kick"],r["rate"]]
    assert not settings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    straight()
    rings()
    print("06   Verified rotation balance, energy controls, ring detection and size checks")
