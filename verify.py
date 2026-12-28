"""Check the saved measurements without running C/C++."""
import csv
import json
from collections import Counter, defaultdict
from math import atan2, isfinite, pi
import subprocess
import sys

from experiments_util import WITHHELD, experiment


def rows(number, name):
    with open(experiment(number)/name) as f:
        return list(csv.DictReader(f))


def verify_box():
    for path, expected in (("study.csv", {".6":1, ".8":32, "1.0":32}),
                           ("one_minimum.csv", {"1.0":0, "1.8":31})):
        data = [r for r in rows(2,path) if r["sites_per_axis"] == "64"]
        for speed, hits in expected.items():
            group = [r for r in data if float(r["speed"]) == float(speed)]
            assert len(group) == 21*32
            assert len({r["seed"] for r in group if int(r["verified_loops"])}) == hits
            assert all(int(r["closed_loops"]) == 0 for r in group if int(r["time"]) >= 20)
    for prefix in ("","strict_"):
        event = rows(2,prefix+"event.csv")
        geometry = json.loads((experiment(2)/(prefix+"paths.json")).read_text())
        finest = [r for r in event if int(r["sites_per_axis"]) == 256]
        assert len(finest) + 1 == len(geometry["frames"])
        assert any((r["loops_at_start"],r["loops_at_end"],r["connected_sheets"],
                    r["euler_characteristic"]) == ("2","1","1","-1") for r in finest)
        for i,r in enumerate(finest):
            for j,side in ((i,"start"),(i+1,"end")):
                assert float(r[side+"_time"]) == geometry["times"][j]
                assert int(r["loops_at_"+side]) == len(geometry["frames"][j])
    print("02   Verified loop counts and both reconstructed mergers")


def verify_twist():
    data = rows(3,"results.csv")
    samples = rows(3,"lengths.csv")
    assert len(samples) == 432
    box_counts = {r["seed"]:int(r["verified_loops"]) for r in rows(2,"study.csv")
                  if (r["sites_per_axis"],r["speed"],r["time"]) == ("64","1.0","4")}
    assert Counter(r["box_seed"] for r in samples) == box_counts
    starts = {s["id"]:float(s["length"]) for s in samples}
    for r in data:
        assert float(r["max_relative_energy_rise"]) < 1e-8
        if r["case"] == "start":
            assert abs(starts[r["id"]]-float(r["initial_length"])) < 1e-7
        if r["status"] == "settled":
            assert abs(float(r["length"])-float(r["predicted_length"])) < .001
        else:
            assert r["status"] == "cutoff" and float(r["length"]) <= 2

    def select(case,mesh="4",t=".04"):
        group = [r for r in data if r["case"] == case and r["mesh_factor"] == mesh
                 and float(r["tension"]) == float(t)]
        index = {r["id"]:r for r in group}
        assert len(index) == len(group)
        return index

    for mesh,counts in [("1",(71,4)),("2",(73,3)),("4",(76,3))]:
        group = select("start",mesh)
        high = select("start",mesh,".10")
        assert group.keys() == high.keys() == starts.keys()
        assert all(r["status"] == "cutoff" for r in high.values())
        settled = {i:r for i,r in group.items() if r["status"] == "settled"}
        assert Counter(abs(round(float(r["turns"]))) for r in settled.values()) == dict(enumerate(counts,1))
    for case, tension in [("squeeze",.04), ("stretch",.04), ("tighten",.06), ("overload",.10),
                          ("free_tilt",.04), ("limited_tilt",.04)]:
        test = select(case,t=tension)
        assert test.keys() == settled.keys()
        for i,r in test.items():
            if case in ("free_tilt","overload"):
                assert r["status"] == "cutoff"
            else:
                assert r["status"] == "settled" and r["turns"] == settled[i]["turns"]
                if tension == .04:
                    assert abs(float(r["length"])-float(settled[i]["length"])) < .001
    js = (experiment(3)/"traces.js").read_text().strip()
    examples = json.loads(js.removeprefix("window.twistData = ").removesuffix(";"))
    for i,cases in examples.items():
        assert len(cases) == 7
        for case, trace in cases.items():
            t = {"tighten":.06,"overload":.10}.get(case,.04)
            assert abs(trace[-1][1]-float(select(case,t=t)[i]["length"])) < 1e-5
    print("03   Verified three meshes, paired perturbations and replay endpoints")


def verify_core():
    groups = defaultdict(list)
    for r in rows(4, "core.csv"):
        key = (r["case"], int(r["g"]), float(r["h"]), int(r["half_width"]), float(r["dt"]))
        groups[key].append(r)
    expected = {(case, g, h, 12, .4*h) for h in (.5, .25, .125)
                for case, g in (("vortex", 0), ("vortex", 2), ("vortex", 4), ("uniform", 4))}
    assert groups.keys() == expected | {("vortex", 4, .25, 12, .05), ("vortex", 4, .25, 18, .1)}
    centers = []
    for (case, g, *_), series in groups.items():
        assert [int(r["time"]) for r in series] == list(range(0, 81, 2))
        assert all(int(r["u_turns"]) == (case == "vortex") for r in series)
        assert all(float(series[0][k]) == .001 for k in ("center_v", "inner_rms", "outer_rms"))
        energy = [float(r["energy"]) for r in series]
        assert all(0 <= b <= a + 1e-8 for a,b in zip(energy, energy[1:]))
        end = series[-1]
        center = float(end["center_v"])
        if case == "vortex" and g == 4:
            assert .38 < center < .40 and float(end["inner_rms"]) > 100*float(end["outer_rms"])
            assert max(abs(float(r["center_v"])-center) for r in series[-11:]) < 1e-5
            centers.append(center)
        else:
            assert max(float(end[k]) for k in ("center_v", "inner_rms", "outer_rms")) < 1e-8
    assert max(centers)-min(centers) < .0002
    modes = rows(4, "modes.csv")
    assert [int(r["g"]) for r in modes] == [2, 4]
    for r in modes:
        lo, hi = float(r["lower"]), float(r["upper"])
        assert float(r["h"]) == .25 and 0 <= hi-lo < .001
        assert (hi < 0 if r["g"] == "2" else lo > 0)
    print("04   Verified localization, controls, energy, grid checks and growth bounds")


def verify_coupled():
    baseline = {(int(r["seed"]), int(r["sites_per_axis"]), int(r["time"])): r
                for r in rows(2, "study.csv") if float(r["speed"]) == 1}
    expected = {(20261221+i, n, t, g) for n,count in [(64,8),(128,4)]
                for i in range(count) for t in [*range(1,17),20,24] for g in (0,4)}
    totals = defaultdict(Counter)
    for r in rows(5, "paired.csv"):
        seed,n,t,g = (int(r[k]) for k in ("seed","sites_per_axis","time","g"))
        expected.remove((seed,n,t,g))
        closed, verified = int(r["closed_loops"]), int(r["verified_loops"])
        counts = [int(r[k]) for k in ("zero_turns","nonzero_turns","unresolved")]
        assert min(counts) >= 0 and sum(counts) == verified <= closed
        assert bool(r["core_rms"]) == bool(verified)
        assert isfinite(float(r["bulk_rms"])) and float(r["bulk_rms"]) >= 0
        if verified:
            assert isfinite(float(r["core_rms"])) and float(r["core_rms"]) >= 0
        totals[n,g].update(dict(zip(("zero", "nonzero", "unresolved"), counts)))
        if g == 0:
            assert all(r[k] == baseline[seed,n,t][k] for k in ("closed_loops","verified_loops"))
        if t >= 16:
            assert closed == 0
    assert not expected
    for key, counts in { (64,0): (0,0,400), (64,4): (50,1,349),
                         (128,0): (0,0,207), (128,4): (26,2,179) }.items():
        assert tuple(totals[key][k] for k in ("zero", "nonzero", "unresolved")) == counts
    print("05   Verified all matched boxes and original controls")


def verify_event():
    event = rows(5, "event.csv")
    index = {(int(r["sites_per_axis"]), int(r["g"]), float(r["time"])):r for r in event}
    runs = json.loads((experiment(5)/"event.json").read_text())
    assert len(index) == len(event) == 46
    assert sorted((j["sites_per_axis"],j["g"]) for j in runs) == [(64,0),(64,4),(128,0),(128,4)]
    for run in runs:
        n, g = run["sites_per_axis"], run["g"]
        assert run["seed"] == 20261226
        frames = run["frames"]
        assert [f["time"] for f in frames] == [i/10 for i in range(68,83,128//n)]
        for frame in frames:
            t, loops = frame["time"], frame["loops"]
            r = index[n,g,t]
            assert int(r["seed"]) == run["seed"] and len(loops) == int(r["closed_loops"])
            if not loops:
                assert t >= 8 and not r["longest_length"]
                continue
            first = loops[0]
            assert first["length"] == float(r["longest_length"])
            assert first["around_unit"] == bool(int(r["around_unit"]))
            assert first["min_v"] == float(r["min_v"])
            assert first["along"] == (int(r["abs_along"]) if r["abs_along"] else None)
            for loop in loops:
                z = [complex(x,y) for _,_,_,x,y in loop["samples"]]
                assert len(z) >= 4 and len(z)%2 == 0
                assert abs(min(map(abs,z))-loop["min_v"]) < 1e-6
                if loop["along"] is not None:
                    assert loop["min_v"] >= .01
                    for values in (z, z[::2]):
                        steps = [a.conjugate()*b for a,b in zip(values,values[1:]+values[:1])]
                        assert all(s.real > 0 for s in steps)
                        turns = sum(atan2(s.imag,s.real) for s in steps)/(2*pi)
                        assert abs(abs(turns)-loop["along"]) < 1e-6
            if g == 4 and t in (6.8, 7, 7.2):
                assert first["around_unit"] and first["along"] == 1 and r["mirrored_abs_along"] == "1"
            if g == 4 and n == 128 and t in (7.7, 7.8, 7.9):
                assert first["along"] == {7.7:1, 7.8:None, 7.9:0}[t]
        split = index[n,g,frames[1]["time"]]
        assert len(frames[0]["loops"]) == 1 and len(frames[1]["loops"]) == 2
        assert split["sheets_since_prev"] == "1" and split["chi_since_prev"] == "-1"
        assert next(f["time"] for f in frames if not f["loops"]) == (8.2 if n == 64 else 8)
    print("05   Verified the split and turns along the reconstructed loops")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    if sys.argv[1:] == ["--quick"]:
        verify_box()
        verify_twist()
        raise SystemExit(0)
    if sys.argv[1:]:
        raise SystemExit("Usage: python verify.py [--quick]")
    print("Withheld:", *sorted(WITHHELD), flush=True)
    print("141 and 164 cover model calculations only.", flush=True)
    subprocess.run([sys.executable, "-B", "verify.py"], cwd=experiment(1), check=True)
    verify_box()
    verify_twist()
    verify_core()
    verify_coupled()
    verify_event()
    for number in range(6, 678):
        if number in WITHHELD:
            continue
        subprocess.run([sys.executable, "-B", "check.py"], cwd=experiment(number), check=True)
    print(f"Saved checks passed for {677 - len(WITHHELD)} studies, including two partial studies.")
