"""Check fixed probes, transfer and conservation, then track every anchored continuation."""
from collections import defaultdict, namedtuple
import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import dist, fsum, isclose, isfinite
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/"50-formation"
sys.path.insert(0, str(PREVIOUS))

# The clearance, position, count and concentration rules for individual faces
# are identical to 50. The anchor and the time-20 test below are new.
spec = spec_from_file_location("face_checks", PREVIOUS/"check.py")
faces = module_from_spec(spec)
spec.loader.exec_module(faces)

SOURCES = ((0, 0, 62), (2, -1, 62), (1, 1, 72), (4, 1, 150))
GRIDS = ((1., .25), (2/3, 1/6))
CUTS = (14, 18)
TIMES = range(0, 121, 2)
KEY = "h dt seed shear source outer"
TABLES = {
    "probes": ("x y z nx ny nz cx cy cz valid turn minimum mass peak core shell "
               "kept strength q0 half0"),
    "records": ("time q sink work defect half error peak x y z q8 core shell local "
                "faces small best_small large best_large bound"),
    "hits": "time x y z nx ny nz strength q8 peak core shell local",
}
OPTIONAL = {"hits": {"q8", "peak", "core", "shell"}, "records": set(), "probes": {"turn"}}
Chain = namedtuple("Chain", "anchors last loss")


def read(folder, name):
    with (folder/(name+".csv")).open() as file:
        rows = csv.reader(file)
        columns = (KEY+" "+TABLES[name]).split()
        assert next(rows) == columns
        for values in rows:
            row = {k: float(x) if x else None for k, x in zip(columns, values, strict=True)}
            assert all(k in OPTIONAL[name] if x is None else isfinite(x) for k, x in row.items())
            yield tuple(row[k] for k in KEY.split()), row


def xyz(row, prefix=""):
    return tuple(row[prefix+k] for k in "xyz")


def strongest():
    """Choose in file order on the main grid. Concentration is a separate test."""
    eligible = defaultdict(list)
    for key, r in faces.read(PREVIOUS, "turns"):
        source = r["seed"], r["shear"], r["time"]
        mode = "noisy" if r["seed"] else "prepared"
        if source in SOURCES and key == (1, 32, .25, 24, mode, *source[:2], 1):
            if r["after"] == 0 and max(map(abs, xyz(r))) <= 12:
                eligible[source].append(r)
    return {s: max(eligible[s], key=lambda r: r["strength"]) for s in SOURCES}


def check_probe(probe, original, initial):
    h = probe["h"]
    assert xyz(probe) == xyz(original) and xyz(probe, "n") == xyz(original, "n")
    shifted = xyz(probe, "c")
    assert max(map(abs, shifted)) <= .5*h+1e-12
    for a, b in zip(xyz(probe), shifted):
        assert abs((a-b)/h-round((a-b)/h)) < 1e-12
    assert probe["valid"] in (0, 1)
    assert probe["turn"].is_integer() if probe["valid"] else probe["turn"] is None
    # Every interpolation vertex for a radius-6 probe lies inside the unchanged
    # radius-8 ball on both grids. The cut may change the surrounding shell.
    assert probe["minimum"] >= 0 and abs(probe["minimum"]-probe["strength"]) < 1e-10
    assert probe["kept"] == (probe["valid"] and probe["turn"] == 1 and probe["minimum"] >= .10)
    assert probe["peak"] >= probe["core"] >= 0 and probe["shell"] >= 0
    local = probe["mass"] >= 100 and probe["peak"] >= .16 and probe["core"] >= 2*probe["shell"]
    if h == 1:
        assert probe["kept"] and original["local"] == local
        # On the main grid the transferred position is itself a face center.
        hit, = [r for r in initial if xyz(r) == shifted]
        assert dist(xyz(hit, "n"), xyz(probe, "n")) < 1e-8
        for name, k in (("minimum", "strength"), ("mass", "q8"), ("peak", "peak"),
                        ("core", "core"), ("shell", "shell")):
            assert isclose(probe[name], original[k], rel_tol=1e-8)
            if k != "shell":
                assert isclose(probe[name], hit[k], rel_tol=1e-8)
        assert hit["shell"] <= probe["shell"]+1e-12
    return local


def chain(probe, hits, joint):
    """Start at elapsed time zero. A failed step permanently ends the search."""
    reached = [(xyz(probe, "c"), xyz(probe, "n"))]
    last, anchors = None, 0
    for t in TIMES:
        current = []
        limit = 2 if t == 0 else 3
        linked = False
        for face in hits.get(t, []):
            p, n = xyz(face), xyz(face, "n")
            if any(dist(p, x) <= limit+1e-12 and sum(a*b for a, b in zip(n, m)) >= .5-1e-12
                   for x, m in reached):
                linked = True
                if not joint or t < 20 or face["local"]:
                    current.append((p, n))
        if t == 0:
            anchors = len(current)
        if not current:
            why = "no faces" if not hits.get(t) else "concentration" if linked else "no link"
            return Chain(anchors, last, f"{why} at {t}")
        reached, last = current, t
    return Chain(anchors, last, None)


def chain_controls():
    def face(x, local=1, nx=1):
        return dict(x=x, y=0, z=0, nx=nx, ny=(1-nx*nx)**.5, nz=0, local=local)

    probe = dict(cx=0, cy=0, cz=0, nx=1, ny=0, nz=0)
    # The closest starting face is a dead end. The other is at both cutoffs.
    hits = {t: [face(5, local=int(t >= 20))] for t in TIMES}
    hits[0] = [face(-.1), face(2, nx=.5)]
    assert chain(probe, hits, True) == Chain(2, 120, None)
    hits[20] = [face(5, local=0)]
    assert chain(probe, hits, True) == Chain(2, 18, "concentration at 20")
    assert chain(probe, hits, False).last == 120
    for broken in ([], [face(5, nx=-1)], [face(8.01)]):
        hits[10] = broken
        assert chain(probe, hits, False).last == 8
    hits[0] = [face(2.01), face(1, nx=.49)]
    assert chain(probe, hits, False).last is None


def check_run(probe, records, hits):
    assert sorted(records) == list(TIMES) and hits.keys() <= records.keys()
    q0, half0 = probe["q0"], probe["half0"]
    assert records[0]["q"] == q0 > 0 and records[0]["half"] == half0 > 0
    assert records[0]["sink"] == records[0]["work"] == records[0]["defect"] == 0
    work = 0
    for t in TIMES:
        r = records[t]
        assert r["work"] >= work
        work = r["work"]
        assert abs(fsum([r["q"], r["sink"], -q0])) < 1e-9*q0
        error = fsum([r["half"], work, -r["defect"], -half0])
        assert abs(error) < 1e-9*half0 and abs(error-r["error"]) < 1e-11*half0
        assert max(map(abs, xyz(r))) <= 12+1e-12
        assert all(abs(x/r["h"]-.5-round(x/r["h"]-.5)) < 1e-10 for x in xyz(r))
        faces.concentration(r, True)
        faces.check_faces(dict(r, inner=24), hits.get(t, []))
    turn, joint = (chain(probe, hits, joint) for joint in (False, True))
    assert turn.anchors == joint.anchors
    assert joint.last is None or joint.last <= turn.last
    return turn, joint


def check(folder=HERE, details=False):
    chain_controls()
    chosen = strongest()
    probes, records, hits = {}, defaultdict(dict), defaultdict(lambda: defaultdict(list))
    for key, r in read(folder, "probes"):
        assert key not in probes
        probes[key] = r
    for key, r in read(folder, "records"):
        assert r["time"] not in records[key]
        records[key][r["time"]] = r
    for key, r in read(folder, "hits"):
        hits[key][r["time"]].append(r)
    keys = [(*grid, *source, outer) for source in SOURCES for grid in GRIDS for outer in CUTS]
    assert records.keys() == probes.keys() == set(keys) and hits.keys() <= records.keys()
    pre, turns, both, final = defaultdict(list), defaultdict(list), defaultdict(list), 0
    for key in keys:
        r = probes[key]
        source = key[2:5]
        seed = source[0]
        local = check_probe(r, chosen[source], hits[key].get(0, []))
        for name in TABLES["probes"].split()[:-2]:
            assert r[name] == probes[*key[:-1], 14][name]
        turn, joint = check_run(r, records[key], hits[key])
        pre[seed].append(local)
        turns[seed].append(r["kept"] and turn.last == 120)
        both[seed].append(r["kept"] and joint.last == 120)
        end = records[key][120]
        final += int(end["local"])
        if details:
            contrast = r["core"]/r["shell"] if r["shell"] else float("inf")
            print(f"seed {seed}, h={key[0]:.4g}, cut {key[-1]}, probe {r['turn']}, "
                  f"minimum {r['minimum']:.5f}, kept {bool(r['kept'])}, "
                  f"pre-cut contrast {contrast:.5f}, concentrated {local}")
            print("   turn", turn, "joint", joint, "final bright site concentrated",
                  bool(end["local"]), "final turn faces", int(end["large"]))

    def passes(table):
        return [seed for seed, values in table.items() if all(values)]

    print(f"52   Verified {len(keys)} releases. Final bright-site concentration {final}/{len(keys)}. "
          f"Seeds passing both grids and cuts (0 is prepared) include {passes(pre)} before cutting, "
          f"{passes(turns)} for turns and {passes(both)} for turns with concentration.")


if __name__ == "__main__":
    check(details="--details" in sys.argv)
