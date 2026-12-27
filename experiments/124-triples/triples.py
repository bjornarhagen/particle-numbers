"""Signed winding contributions from exact launches of selected triples."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path

import launch


HERE = Path(__file__).resolve().parent
TRIPLES = ("026", "017", "028", "037", "038", "014", "015")
PAIRS = [
    ((0,1,6,10,12,19), (0,6,7,12,16,25)),
    ((0,2,5,12,20,23), (0,2,5,9,12,21)),
    ((0,1,3,9,12,22), (0,1,3,13,19,22)),
    ((0,2,4,9,12,18), (0,2,4,9,18,21)),
]
CATALOG = ("gaps symmetric earlier_masks previous_turns trial winding certified "
           "coeff119AB coeff119CD coeff121AB coeff121CD")
CONTRAST = ("tick "+" ".join("W"+s for s in TRIPLES)+" "+
            " ".join(f"{label}_k{k}" for label in ("gap119AB","gap119CD","gap121AB","gap121CD")
                     for k in (7,8,9)))


def rows(name):
    with (HERE/(name+"111.csv")).open() as f:
        yield from csv.DictReader(f)


def gaps(points):
    gaps = [(points[i]-points[i-1]) % 27 for i in range(3)]
    order = tuple(sorted(gaps))
    if len(set(gaps)) < 3:
        return order, 0
    j = gaps.index(order[0])
    return order, 1 if gaps[(j+1)%3] == order[1] else -1


def local(points):
    # Within nine slots the containing arc has a unique first marked slot.
    values = Counter()
    for size in range(3, 7):
        for subset in combinations(points, size):
            arc = min((tuple(sorted((j-x)%27 for j in subset)) for x in subset),
                      key=lambda s:s[-1])
            if arc[-1] >= 9:
                continue
            reverse = tuple(arc[-1]-j for j in reversed(arc))
            if reverse != arc:
                values[min(arc, reverse)] += 1 if arc < reverse else -1
    return values


def coefficients():
    for x, y in PAIRS:
        a = local(x)
        a.subtract(local(y))
        assert all(len(s)==3 for s,c in a.items() if c)
        yield {"".join(map(str, s)):c for s,c in a.items() if c}


def join(values):
    return " ".join(map(str, values))


def catalog(trials, coeff):
    masks = {r["mask"]:gaps(list(map(int, r["marks"].split())))
             for r in rows("masks") if r["size"]=="3"}
    old = defaultdict(list)
    for row in rows("trials"):
        j = row["mask"]
        if j in masks and row["setting"]=="0" and row["mesh"]=="time":
            shape, sign = masks[j]
            turns = int(row["turns"])
            assert sign or not turns
            old[shape].append((int(j), sign*turns))
    wi = launch.TRIAL.split().index("winding")
    ci = launch.TRIAL.split().index("certified")
    new = {row[0]: (row[wi], row[ci]) for row in trials}
    for a in range(1, 10):
        for b in range(a, (27-a)//2+1):
            g = (a, b, 27-a-b)
            records = sorted(old[g])
            key = f"0{a}{a+b}" if a+b <= 8 else ""
            label = key if key in TRIPLES else ""
            yield (join(g), int(len(set(g)) < 3), join(i for i,_ in records),
                   join(w for _,w in records), label or "-", *new.get(label, ("","")),
                   *(c.get(key,0) for c in coeff))


def contrasts(patches, coeff):
    changes = defaultdict(Counter)
    for cell in patches:
        changes[cell[2]][cell[0]] += cell[4]-cell[5]
    current = Counter()
    for tick in sorted({0,launch.STEPS,*changes}):
        if tick not in (0, launch.STEPS) and not any(changes[tick].values()):
            continue
        current.update(changes[tick])
        forecasts = []
        for weights in coeff:
            for k in (7,8,9):
                forecasts.append(sum(m*current[label] for label,m in weights.items()
                                     if int(label[-1]) < k))
        yield tick, *(current[s] for s in TRIPLES), *forecasts


def main():
    if launch.HERE != HERE:
        raise RuntimeError("Use python run.py 124 to stage the driver.")
    # Block generation uses the same reference density 2/9 as 119, even for a triple.
    launch.CASES = {label:tuple(map(int,label)) for label in TRIPLES}
    trials, profiles, states, patches, controls = [], [], [], [], []
    for label in TRIPLES:
        for bits in (128, 1536, 2048, 2560):
            control, result = launch.trajectory(label, bits)
            controls.append(control)
            if result is not None:
                trial, steps, layers, cells = result
                trials.append(trial)
                profiles.extend(steps)
                states.extend(layers)
                patches.extend(cells)
                print("124", label, "terminal", trial[:14], flush=True)
                break
        else:
            print("124", label, "no valid enclosure", flush=True)
    launch.save("trials", launch.TRIAL, trials)
    launch.save("envelope", launch.PROFILE, profiles)
    launch.save("states", launch.STATE, states)
    launch.save("patches", launch.PATCH, patches)
    launch.save("controls", launch.CONTROL, controls)
    coeff = list(coefficients())
    assert set().union(*coeff) <= set(TRIPLES)
    launch.save("catalog", CATALOG, catalog(trials, coeff))
    complete = len(trials) == len(TRIPLES) and all(row[8] == 0 for row in trials)
    launch.save("contrasts", CONTRAST, contrasts(patches, coeff) if complete else [])


if __name__ == "__main__":
    main()
