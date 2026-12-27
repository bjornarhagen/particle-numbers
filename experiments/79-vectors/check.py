"""Rebuild the geometry from distances between the recorded signals."""
from collections import defaultdict
import csv
from itertools import combinations, product
from pathlib import Path

import numpy as np

from vectors import measure


HERE = Path(__file__).resolve().parent
SOURCE = HERE if (HERE/"words.csv").is_file() else HERE.parent/"69-memory"


def rows(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def controls():
    signs = np.array(list(product((-1, 1), repeat=4)))
    t = np.arange(600)*np.pi/10
    for ratio in (1., .5, .25):
        wave = signs@np.cos(t+2*np.pi*ratio*np.arange(4)[:, None])
        score, faces = measure(wave, ratio)
        assert len(faces) == 24 and score[0] == (2 if ratio == .25 else 1)
        assert max(score[-2:]) < 1e-12
        wave[-1] += 2*np.sin(2*t)
        assert measure(wave, ratio)[0][-1] > .9
    wave[1] = wave[0]
    assert measure(wave, .25)[0][-1] is None


def score(ids, data, key, table, faces):
    # For each pair, subtract the mean of the difference. This removes
    # absolute offsets without using the production centering routine.
    delta = data[:, None]-data
    d2 = np.var(delta, axis=2)
    centering = np.eye(16)-np.ones((16,16))/16
    gram = -.5*centering@d2@centering
    eigen = np.linalg.eigvalsh(gram)[::-1]
    power = np.trace(gram)
    share = np.cumsum(eigen)/power
    dim = 1+np.count_nonzero(share < .99)
    r = table[key]
    assert dim == int(r["dimensions"])
    lengths, angles, closure = [], [], []
    for word, index in ids.items():
        for i, j in combinations([k for k,s in enumerate(word) if s == "m"], 2):
            left = word[:i]+"p"+word[i+1:]
            right = word[:j]+"p"+word[j+1:]
            last = left[:j]+"p"+left[j+1:]
            row = faces[key,index,i,j]
            words = (word,left,right,last)
            assert tuple(int(row[s]) for s in ("low","left","right","high")) == tuple(ids[w] for w in words)
            a,b,c,d = (sorted(ids).index(w) for w in words)
            l,m = np.sqrt([d2[a,b],d2[a,c]])
            cosine = (l*l+m*m-d2[b,c])/(2*l*m)
            target = 1. if (j-i)*float(key[2])%1 == 0 else -1. if (j-i)*float(key[2])%1 == .5 else 0.
            # A signed combination of four points with coefficients summing
            # to zero has norm determined entirely by its six distances.
            square = d2[a,b]+d2[a,c]+d2[b,d]+d2[c,d]-d2[a,d]-d2[b,c]
            err = 2*np.sqrt(max(square,0))/(l+m)
            lengths.extend((l,m))
            angles.append(abs(cosine-target))
            closure.append(err)
            want = (l,m,cosine,target,err)
            actual = [float(row[n]) for n in ("length_i","length_j","cosine","target","error")]
            np.testing.assert_allclose(actual, want, rtol=2e-10, atol=2e-10)
    values = (share[0], share[1], np.sqrt(power/16), min(lengths), max(lengths), max(angles), max(closure))
    actual = [float(r[n]) for n in ("first","plane","size","smallest","largest","worst_angle","worst_closure")]
    np.testing.assert_allclose(actual, values, rtol=2e-10, atol=2e-10)
    return np.r_[dim, values]


def check():
    controls()
    source = rows(SOURCE/"words.csv")
    blocks = defaultdict(dict)
    for row in source:
        if len(row["word"]) == 4:
            blocks[row["grid"],row["push"],row["ratio"]][row["word"]] = int(row["id"])
    assert len(blocks) == 9
    with (SOURCE/"history.csv").open() as f:
        assert f.readline().strip() == "id,time,q12,center"
        raw = np.loadtxt(f, delimiter=",").reshape(146,1601,4)
    assert np.isfinite(raw).all()
    assert np.all(raw[:,:,0] == np.arange(146)[:, None])
    assert np.all(raw[:,:,1] == np.arange(1601)*10)

    def key(r):
        return r["grid"], r["push"], r["ratio"], r["signal"], int(r["start"]), r["shift"]

    table = rows(HERE/"spaces.csv")
    spaces = {key(r): r for r in table}
    assert len(spaces) == len(table) == 108
    table = rows(HERE/"faces.csv")
    faces = {(key(r),int(r["low"]),int(r["i"]),int(r["j"])): r for r in table}
    assert len(faces) == len(table) == 2592
    for params, ids in blocks.items():
        assert len(ids) == 16
        for name, start in product(("q12","center"),(4000, 10000)):
            data = raw[[ids[w] for w in sorted(ids)], start//10:start//10+600, 2+(name == "center")]
            for mode in ("none","common","apart"):
                lag = {"none":np.zeros(16,int),"common":np.full(16,11),"apart":11*np.arange(16)}[mode]
                x = np.take_along_axis(data, (np.arange(600)-lag[:, None])%600, axis=1)
                metrics = score(ids, x, (*params, name, start, mode), spaces, faces)
                if mode == "none":
                    original = metrics
                elif mode == "common":
                    np.testing.assert_allclose(metrics, original, atol=1e-10)
            if float(params[1]) == .0001:
                assert original[0] == (2 if float(params[2]) == .25 else 1)
                assert original[-1] < .0016 and original[-2] < .02
                assert metrics[0] >= 7 and metrics[-1] > 2
            else:
                assert original[0] >= 3 and original[-1] > 2
    print("79   Recovered all 108 geometries and 2,592 parallelogram tests from pair distances")


if __name__ == "__main__":
    check()
