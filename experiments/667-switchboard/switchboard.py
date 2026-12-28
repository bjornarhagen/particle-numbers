"""Compare retention, readout and probability rules on paired hidden changes."""

import csv
import random
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RATES = ((2, 200), (2, 200), (5, 150), (10, 300))
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
NOISE = tuple(tuple(q for q, weight in enumerate(law, -2) for _ in range(weight)) for law in LAWS)
FULL = ((38, 32), (46, 64), (34, 16), (2, 8))
GRID = (*range(4, 33), 64)
FIXED = tuple((k, 1-k/320, k/320, k/32) for k in GRID)
RULES = (*range(12), *(b+k for b in (100, 200, 300) for k in GRID))
DETAIL = (*range(12), 104, 116, 204, 216, 304, 316)


def policy(prob):
    if abs(prob-2/3) <= 1e-12:
        raise ArithmeticError("Bayes cut", prob)
    return int(prob > 2/3)


class Joint:
    """Predict first. Apply the current observation, mix rates, then mix laws."""
    def __init__(self, j, rates):
        self.flip = j/2048
        self.slow, self.fast = (h/1000 for h in rates)
        self.probs = .25, .25, .25, .25

    def step(self, emission):
        a, b, c, d = self.probs
        answer = policy(a+c)
        u, v = emission
        a, b, c, d = a*u, b*v, c*u, d*v
        r = self.flip
        total = a+b+c+d
        a, c = ((1-r)*a+r*c)/total, ((1-r)*c+r*a)/total
        b, d = ((1-r)*b+r*d)/total, ((1-r)*d+r*b)/total
        p, q = self.slow, self.fast
        self.probs = ((1-p)*a+p*b, (1-p)*b+p*a, (1-q)*c+q*d, (1-q)*d+q*c)
        return answer


class Memory:
    def __init__(self, j, rates):
        self.joint = Joint(j, rates)
        self.assumed = Joint(j, RATES[0])
        self.full = Joint(j, rates)
        self.posterior = .5
        self.run = 0
        self.u, self.v = 0., .04
        self.variable = [0.]*4
        self.states = [0.]*65

    def step(self, d, t, law, fast, hazard):
        x = 1 if d % 2 == 0 else -1
        emission = (3, 2) if x == 1 else (2, 3)
        prior = self.posterior*(1-hazard)+(1-self.posterior)*hazard
        votes = (0, int(law == 0), self.joint.step(emission), self.assumed.step(emission),
                 self.full.step(FULL[abs(d)]), policy(prior), int(self.run == 3))
        on = [r for r, high in enumerate(votes) if high]
        self.posterior = prior*emission[0]/(prior*emission[0]+(1-prior)*emission[1])
        self.run = min(3, self.run+1) if x > 0 else 0
        if t and abs(self.v-.04) <= 1e-12:
            raise ArithmeticError("rate call", t, self.v)
        slow = int(self.v > .04)
        r = max(0., min(1., (self.v-.03)/.02))
        a = .8+.1875*r*r*(3-2*r)
        decay = a, 1.7875-a, (.8 if fast else .9875), a
        for i, m in enumerate(self.variable):
            if abs(m-.125) <= 1e-12:
                raise ArithmeticError("variable cut", t, i, m)
            if m > .125:
                on.append(i+7)
            self.variable[i] = decay[i]*m+(.0125 if i < 3 else 1-a)*x

        # One normalized state serves all three grid readouts.
        # Fixed gain .0125 scales it by 4/k. Threshold control uses
        # .0125/(1-a). Both factors lie in [1/16,1].
        scaled = 10*(1-a)
        if slow and self.states[4] > .125:
            on.append(11)
        for k, c, gain, cut in FIXED:
            m = self.states[k]
            if (abs(m-.125) <= 1e-12 or abs(m-cut) <= 1.6e-11 or abs(m-scaled) <= 1.6e-11):
                raise ArithmeticError("grid cut", t, k, m)
            if m > cut:
                on.append(100+k)
            if m > .125:
                on.append(200+k)
            if m > scaled:
                on.append(300+k)
            self.states[k] = c*m+gain*x
        self.u = .95*self.u+.05*x
        self.v = .998*self.v+.002*self.u**2
        return on, slow


class Scores:
    def __init__(self):
        self.n = [0, 0]
        self.slow = self.hits = 0
        self.changes = {r: [0, 0, 0] for r in RULES}

    def add(self, law, s, d, active, slow):
        self.n[law] += 1
        self.slow += slow
        self.hits += int((d > 0)-(d < 0) == s)
        change = (int(s == d+1)-int(s == d)) if d in (-1, 0) else 0
        for r in active:
            row = self.changes[r]
            row[law] += 1
            row[2] += change

    def read(self, rule):
        a, b, delta = self.changes[rule]
        weighted = 52*self.n[0]+88*self.n[1]+20*a-40*b
        return sum(self.n), a, b, self.hits+delta, weighted, self.slow


def histories(arm, j, seed):
    rates = RATES[arm]
    rng = random.Random(seed)
    paths = [(fast, initial, Memory(j, rates)) for fast, initial in product(range(2), repeat=2)]
    scores = [Scores() for _ in range(12)]
    flips = [0, 0]
    rel = 0
    last = None
    for t in range(4096):
        draw, coin = rng.randrange(2048), rng.randrange(1000)
        if t:
            if draw < j:
                rel ^= 1
                last = t
            for first in (0, 1):
                flips[first] ^= int(coin < rates[first ^ rel])
        y = 431+100*rng.randrange(8)
        s = rng.randrange(3)-1
        quantile = rng.randrange(40)
        differences = []
        for law in NOISE:
            x = y+100*(law[quantile]-s)
            differences.append((y-x)//100)
        age = 0 if last is None else 1+sum(t-last >= limit for limit in (32, 128, 512, 1024))
        for first, initial, state in paths:
            fast, law = first ^ rel, initial ^ flips[first]
            d = differences[law]
            active, slow = state.step(d, t, law, fast, rates[fast]/1000)
            scores[6*fast+age].add(law, s, d, active, slow)
    return scores


def main():
    with ((ROOT/"tests.csv").open("w", newline="") as file,
          (ROOT/"controls.csv").open("w", newline="") as detail):
        tests, controls = (csv.writer(f, lineterminator="\n") for f in (file, detail))
        tests.writerow("arm j seed rule cases onA onB hits expected".split())
        controls.writerow("arm j fast age rule cases onA onB hits expected slowCalls".split())
        for arm, j in product(range(4), (1, 16)):
            start = 667101 if not arm else 667201
            retained = {(i, rule): [0]*6 for i in range(12) for rule in DETAIL}
            for seed in range(start, start+16):
                groups = histories(arm, j, seed)
                assert all(row.n[0] == row.n[1] for row in groups)
                for rule in RULES:
                    cells = [row.read(rule) for row in groups]
                    total = list(map(sum, zip(*cells)))
                    assert total[0] == 16384
                    tests.writerow((arm, j, seed, rule, *total[:5]))
                    if rule in DETAIL:
                        for i, row in enumerate(cells):
                            old = retained[i, rule]
                            retained[i, rule] = [a+b for a, b in zip(row, old)]
            for (i, rule), row in retained.items():
                controls.writerow((arm, j, i//6, i % 6, rule, *row))
            print("667 arm", arm, "j", j, "done", flush=True)


if __name__ == "__main__":
    main()
