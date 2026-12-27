"""Look for a plane and predict fourth corners without fitting sinusoids."""
from collections import defaultdict
import csv
from itertools import combinations, product
from math import cos, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
KEY = "grid push ratio signal start shift"
FACES = KEY+" i j low left right high length_i length_j cosine target error"
SPACES = KEY+" dimensions first plane size smallest largest worst_angle worst_closure"
WORDS = ["".join(word) for word in product("mp", repeat=4)]


def rms(x):
    return np.sqrt(np.mean(x*x))


def measure(x, ratio):
    # The input rows are the 16 independent histories in lexicographic order.
    points = x-x.mean(axis=1, keepdims=True)
    cloud = points-points.mean(axis=0)
    spectrum = np.linalg.svd(cloud, compute_uv=False)**2
    share = spectrum.cumsum()/spectrum.sum()
    dimension = int(np.searchsorted(share, .99))+1
    faces = []
    for i, j in combinations(range(4), 2):
        a, b = 8 >> i, 8 >> j
        target = cos(2*pi*ratio*(j-i))
        for low in range(16):
            if low & (a | b):
                continue
            corners = low, low+a, low+b, low+a+b
            origin, one, two, held = points[list(corners)]
            u, v = one-origin, two-origin
            l, m = rms(u), rms(v)
            if min(l,m) <= 0:
                faces.append((i, j, *corners, l, m, None, target, None))
                continue
            angle = np.mean(u*v)/(l*m)
            error = rms(origin+u+v-held)/(.5*(l+m))
            faces.append((i, j, *corners, l, m, angle, target, error))
    lengths = [x for face in faces for x in face[6:8]]
    ok = min(lengths) > 0
    summary = (dimension, share[0], share[1], rms(cloud), min(lengths), max(lengths),
               max(abs(row[-3]-row[-2]) for row in faces) if ok else None,
               max(row[-1] for row in faces) if ok else None)
    return summary, faces


def main():
    blocks = defaultdict(dict)
    with (HERE/"words.csv").open() as f:
        for r in csv.DictReader(f):
            if len(r["word"]) == 4:
                key = r["grid"], float(r["push"]), float(r["ratio"])
                blocks[key][r["word"]] = int(r["id"])
    history = np.loadtxt(HERE/"history.csv", delimiter=",", skiprows=1).reshape(-1, 1601, 4)
    assert (history[:, :, 0] == np.arange(len(history))[:, None]).all()
    assert (history[:, :, 1] == np.arange(0,16001,10)).all()
    with (HERE/"faces.csv").open("w", newline="") as f, (HERE/"spaces.csv").open("w", newline="") as g:
        out = csv.writer(f, lineterminator="\n")
        spaces = csv.writer(g, lineterminator="\n")
        out.writerow(FACES.split())
        spaces.writerow(SPACES.split())
        for key, words in blocks.items():
            assert set(words) == set(WORDS)
            ids = np.array([words[word] for word in WORDS])
            for channel, signal in enumerate(("q12", "center"), 2):
                for start in (4000, 10000):
                    raw = history[ids, start//10:start//10+600, channel]
                    mixed = np.array([np.roll(row, 11*i) for i, row in enumerate(raw)])
                    for name, data in (("none", raw), ("common", np.roll(raw, 11, axis=1)),
                                       ("apart", mixed)):
                        case = (*key, signal, start, name)
                        summary, faces = measure(data, key[-1])
                        spaces.writerow((*case, *summary))
                        for i, j, a, b, c, d, *numbers in faces:
                            out.writerow((*case, i, j, ids[a], ids[b], ids[c], ids[d], *numbers))
    print(f"Measured {len(blocks)} groups of sixteen histories")


if __name__ == "__main__":
    main()
