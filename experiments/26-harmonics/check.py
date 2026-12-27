"""Verify winding, mode generation and timing directly from the saved tables."""
import csv
from math import ceil, exp, floor, isclose, isfinite, log, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).parent
KEY = "n m q sites amplitude control"
TIMES = (0, 5, 15, 30, 45, 60, 75)


def table(name, columns):
    rows = {}
    with (HERE/name).open() as file:
        for raw in csv.DictReader(file):
            row = {k: v if k == "control" else float(v) if v else None
                   for k, v in raw.items()}
            for col, x in row.items():
                if col != "control" and not (col == "measured_time" and x is None):
                    assert isfinite(x)
            key = tuple(row[k] for k in columns.split())
            assert key not in rows
            rows[key] = row
    return rows


def uniform_response(dt, t):
    """Independent closed-form response to unit initial amplitude at k=0."""
    # The two roots obey (1 + dt/2) z² − (2 + dt²) z + (1 − dt/2) = 0.
    b = 2+dt**2
    d = dt*sqrt(5+dt**2)
    zp, zm = (b+d)/(2+dt), (b-d)/(2+dt)
    first = 1+.5*dt**2+.75j*dt*(1-dt/2)
    scale = (first-zm)/(zp-zm)

    def value(j):
        return abs(scale*zp**j+(1-scale)*zm**j)

    j = floor(t/dt)
    return value(j)*(value(j+1)/value(j))**(t/dt-j)


def check():
    counts = table("counts.csv", KEY)
    spectra = table("spectra.csv", KEY+" time")
    grid = [(n, ceil(n/q-.5), q) for n in range(120, 151) for q in (2, 3, 4)]
    expected = {(n, m, q, 48*m, a, "pair") for n, m, q in grid for a in (.2, .1)}
    for n, m, q in grid:
        if n in (125, 137, 149):
            expected.update((n, m, q, 48*m, .2, c) for c in ("low", "high", "third"))
        if n == 137:
            expected.add((n, m, q, 48*m+1, .2, "pair"))
            expected.update((n, m, q, 96*m, .2, c) for c in ("pair", "low", "high", "third"))
    expected.add((137, 69, 2, 48*69, .2, "pair"))
    assert counts.keys() == expected
    assert spectra.keys() == {(*key, t) for key in expected for t in TIMES}
    for key, row in counts.items():
        n, m, q, sites, a, label = key
        r = n-q*m
        h = 48*pi/sites
        dt = 1/ceil(2/h)
        assert row["residual"] == r and abs(r) <= 2 and isclose(row["dt"], dt)
        k2 = (2*sin(pi*r/sites)/h)**2
        z = exp(row["rate"]*dt)
        assert z > 1 and isclose((1+.5*dt)*z+(1-.5*dt)/z, 2+dt*dt*(1-k2))
        assert isclose(row["first_mixing"], a**3*dt**2/8, rel_tol=1.e-7)
        balance = .1/uniform_response(dt, row["leading_time"])
        assert isclose(row["balance"], balance, rel_tol=1.e-9)
        bias = {"pair": 0., "low": .95*balance, "high": 1.05*balance, "third": 1.e-5*a}
        assert isclose(row["added"], bias[label])
        initial = spectra[*key, 0]
        assert isclose(initial["turns"], n) and initial["dominant"] == n
        assert isclose(initial["h0"], a) and isclose(initial["h1"], a/2)
        assert max(initial[col] for col in ("h2", "h3", "h4")) < 1.e-14
        uniform = row["added"] if label in ("low", "high") else 0.
        assert abs(initial["uniform"]-uniform) < 1.e-14
        # Signed charge from adjacent layers obeys geometric decay with damping.
        charge = 48*pi*.75*(1+.5*dt)*(1.25*a*a+row["added"]**2)
        for t in TIMES:
            s = spectra[*key, t]
            assert abs(s["turns"]-round(s["turns"])) < 1.e-7
            assert 0 < s["min_amplitude"] and 0 <= s["max_angle"] <= pi
            assert abs(s["charge"]/charge-((1-dt/2)/(1+dt/2))**round(t/dt)) < 1.e-9
        erased = label == "high" or (label == "third" and q == 4)
        for t in (60, 75):
            s = spectra[*key, t]
            assert s["min_amplitude"] > .98 and s["max_angle"] < .02
            assert round(s["turns"]) == s["dominant"] == (0 if erased else r)
        assert row["final_turns"] == s["turns"]
        assert row["final_min"] == s["min_amplitude"]
        assert row["final_max_angle"] == s["max_angle"]
        if label == "third" and q == 4:
            assert row["measured_time"] is None
        else:
            assert 0 < row["measured_time"] < 60
        if label == "pair":
            target = f"h{int(q)}"
            assert max(spectra[*key, t]["off_max"] for t in TIMES) < .0001
            assert row["linear_5"] < 1.e-13 and spectra[*key, 5][target] > 1.e-11
            assert abs(s[target]-sqrt(1-k2)) < 1.e-5
            assert abs(row["measured_time"]-row["leading_time"]) < .026

    retained = set(range(120, 151))
    for n, m, q in grid:
        strong = (n, m, q, 48*m, .2, "pair")
        weak = (n, m, q, 48*m, .1, "pair")
        if round(counts[strong]["final_turns"]) == 0:
            retained.discard(n)
        predicted = (2*q-1)*log(2)/counts[strong]["rate"]
        delay = counts[weak]["measured_time"]-counts[strong]["measured_time"]
        assert abs(delay/predicted-1) < .0048
        ratio = spectra[*strong, 5][f"h{q}"]/spectra[*weak, 5][f"h{q}"]
        assert abs(ratio/2**(2*q-1)-1) < .01
        if n == 137:
            finer = counts[n, m, q, 96*m, .2, "pair"]
            assert abs(finer["measured_time"]-counts[strong]["measured_time"]) < .031
            assert abs(counts[strong]["balance"]/finer["balance"]-1) < .02
    assert retained == {121, 125, 127, 131, 133, 137, 139, 143, 145, 149}
    print("26   Verified 229 ring evolutions, 93 delay comparisons and symmetry controls")


if __name__ == "__main__":
    check()
