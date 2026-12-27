"""Read a fresh pulse after equally weighted noisy examples."""

import cmath
import csv
import importlib.util
import math
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT / "source632.py"
if not PATH.exists():
    PATH = ROOT.parent / "632-contrast" / "contrast.py"
SPEC = importlib.util.spec_from_file_location("source632", PATH)
SOURCE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SOURCE)
W = math.sqrt(2)
T = math.pi/W
HEADER = ("m n j y s word arithmetic linear wave arithmeticLabel linearLabel "
          "waveLabel oracle source on off departing reset final").split()


def cases(controls):
    groups = product(range(1, 8), [3]) if controls else product([0], [1, 3, 5])
    for m, n in groups:
        for j, y, s, word in product([1, 4], range(423, 1124, 100), [-1, 0, 1], range(2**n)):
            yield m, n, j, y, s, word


def inputs(key):
    m, n, j, y, s, word = key
    mu = y-100*(m-4 if 3 <= m <= 5 else s)
    history = tuple((mu+(100 if word & (1 << i) else -100))/100 for i in range(n))
    if m == 1:
        history = (history[0],)*n
    spacing = 2*T+{6: -.1, 7: .1}.get(m, 0.)
    return history, y/100, j/32, spacing, m == 2


def simple(history, y, h, spacing, reset):
    n = len(history)
    if reset:
        history = (0.,)*n

    def factor(length, age):
        a = W*length/2
        return cmath.exp(1j*W*(age-length/2))*math.sin(a)/a

    response = y*factor(h, h)
    for k, x in enumerate(reversed(history)):
        response += x*factor(h/n, T+h+k*spacing)/n
    return y-sum(history)/n, response.real


def decide(score):
    return int(score > .5)-int(score < -.5)


def oracle(score, n):
    i = round(score)
    if n != 1 or abs(i) > 2 or abs(score-i) >= .5:
        return 9
    return (-1, 0, -1, 0, 1)[i+2]


class Wave:
    def __init__(self, rate):
        self.solver = SOURCE.Simulation(rate)

    @lru_cache(maxsize=None)
    def encounter(self, state, x, width, free):
        c, p, ledger, _ = self.solver.contact(*state, x/100, width, .42)
        if free:
            energy = SOURCE.energy(c, p)
            c, p = SOURCE.observer(c, p, free, self.solver.rate)
            self.solver.balance(SOURCE.energy(c, p)-energy)
        return (c, p), ledger

    def trial(self, history, y, h, spacing, reset):
        n = len(history)
        state = 1., 0.
        ledgers = []
        for i, x in enumerate(history):
            free = (T if i == n-1 else spacing)-h/n
            state, ledger = self.encounter(state, x, h/n, free)
            ledgers.append(ledger)
        work = -SOURCE.energy(*state) if reset else 0.
        if reset:
            state = 1., 0.
        state, ledger = self.encounter(state, y, h, 0.)
        ledgers.append(ledger)
        launch, on, off, departing = map(sum, zip(*ledgers, strict=True))
        final = SOURCE.energy(*state)
        self.solver.balance(launch+on+off+work-final-departing)
        return -state[1]/(.02*h), (launch, on, off, departing, work, final)


def run(rate):
    wave = Wave(rate)
    tables = []
    for controls in (False, True):
        rows = {}
        for key in cases(controls):
            args = inputs(key)
            score, ledger = wave.trial(*args)
            scores = (*simple(*args), score)
            rows[key] = (*scores, *map(decide, scores), oracle(score, key[1]), *ledger)
        tables.append(rows)
    print(rate, "balance", wave.solver.worst)
    assert wave.solver.worst < 1e-8
    return tables


def save(name, low, high):
    def refinement(span):
        return max((abs(low[k][i]-high[k][i]), k, i) for k in high for i in span)

    scores, energies = refinement(range(3)), refinement(range(7, 13))
    print(name, len(high), "refinement", scores, energies)
    assert scores[0] < 1e-7 and energies[0] < 1e-8
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER)
        for key, values in high.items():
            assert values[3:7] == low[key][3:7]
            out = [v if 3 <= i < 7 else round(v*1e12) for i, v in enumerate(values)]
            assert [decide(v/1e12) for v in out[:3]] == out[3:6]
            assert oracle(out[2]/1e12, key[1]) == out[6]
            writer.writerow((*key, *out))


if __name__ == "__main__":
    coarse = run(256)
    fine = run(512)
    for name, a, b in zip(("tests.csv", "controls.csv"), coarse, fine, strict=True):
        save(name, a, b)
