"""Apply the tests in FALSIFICATION.md without dropping weak or negative observations."""
from collections import defaultdict
import csv
from math import isfinite
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EDGE = .989073
KEY = "h width dt w amplitude quadrant".split()
METRICS = ("drop", "sink", "line")


def rows(path):
    with path.open() as file:
        for row in csv.DictReader(file):
            yield {k: float(v) for k, v in row.items()}


def group(folder, name, fields):
    data = defaultdict(list)
    for r in rows(folder/(name+".csv")):
        data[tuple(r[k] for k in fields)].append(r)
    return data


def measurements(folder=HERE):
    forecasts = group(folder, "forecasts", KEY[:4])
    spectra = group(folder, "spectra", KEY+["start"])
    windows = group(folder, "windows", KEY)
    for launch in rows(folder/"starts.csv"):
        key = tuple(launch[k] for k in KEY)
        theory, = forecasts[key[:4]]
        n = int(theory["n"])
        for start in (32000, 160000):
            points = sorted((r for r in windows[key] if start <= r["start"] < start+128000),
                            key=lambda r: r["start"])
            size = np.array([r["size"] for r in points])
            lost = np.array([r["lost"] for r in points])
            assert len(points) == 4
            # Least squares at equally spaced window centers.
            sink = (3*(lost[3]-lost[0])+lost[2]-lost[1])/320000
            lines = spectra[(*key, start)]
            currents = {off: np.mean([r["current"] for r in lines if r["offset"] == off])
                        for off in (-1, -.25, 0, .25, 1)}
            control = max(abs(currents[o]) for o in (-1, -.25, .25))
            line = currents[0]
            forecast = theory["flux"]*np.mean(size**(2*n))
            yield dict(launch, start=start, n=n, size=np.mean(size), drop=1-size[-1]/size[0],
                       sink=sink, line=line, forecast=forecast, control=control, excess=sink-line,
                       higher=currents[1], order=lines[0]["order"], distance=lines[0]["distance"],
                       positive=line > 0, budget=sink > 0 and abs(line/sink-1) <= .1,
                       predicted=abs(line/forecast-1) <= .1, dominant=line >= 10*control)


def power(series, metric):
    if any(r[metric] <= 0 for r in series):
        return float("nan")
    x = np.log([r["size"] for r in series])
    y = np.log([r[metric] for r in series])
    return float(np.polyfit(x, y, 1)[0])


def span(values):
    values = list(values)
    if not values:
        return "unresolved"
    return f"{min(values):.6g} to {max(values):.6g}"


def regular(data):
    n = data[0]["n"]
    tests = ("positive", "budget", "predicted", "dominant")
    print(f"n={n}    {len(data)} launches")
    for test in tests:
        failures = [(int(r["quadrant"]), r["amplitude"]) for r in data if not r[test]]
        print(f"  {test} failed {len(failures)}", failures or "")
    print("  all tests", sum(all(r[k] for k in tests) for r in data), "of", len(data))
    print("  line / sink", span(r["line"]/r["sink"] for r in data if r["sink"] != 0))
    print("  line / forecast", span(r["line"]/r["forecast"] for r in data))
    print("  line / control", span(r["line"]/r["control"] for r in data if r["control"]))
    print("  next / line", span(r["higher"]/r["line"] for r in data if r["line"]))
    print("  global errors larger than 96000 x |sink|",
          sum(r["error"] > 96000*abs(r["sink"]) for r in data))
    phases = [sorted((r for r in data if r["quadrant"] == q), key=lambda r: r["amplitude"])
              for q in range(4)]
    assert all(len(s) == 3 for s in phases)
    for metric in METRICS:
        target = 2*n-2 if metric == "drop" else 2*n
        fits = [power(s, metric) for s in phases]
        passed = sum(isfinite(f) and abs(f-target) <= .25 for f in fits)
        # Same endpoint comparison as 44, using opposite displacements.
        lo, hi = (sum(phases[q][i][metric] for q in (0, 2)) for i in (0, 2))
        factor = hi/lo if min(lo, hi) > 0 else float("nan")
        print(f"  {metric}  range {span(r[metric] for r in data)}  "
              f"nonpositive {sum(r[metric] <= 0 for r in data)}  "
              f"powers {' '.join(f'{f:.5f}' for f in fits)}  "
              f"passed {passed}/4  endpoint factor {factor:.5g}")
    if n == 4:
        # Diagnostic added after observing extra charge at quadrants 1 and 3.
        print("  exploratory powers for sink minus line",
              " ".join(f'{power(s, "excess"):.5f}' for s in phases))


def report(folder=HERE):
    data = list(measurements(folder))
    for start in (32000, 160000):
        print(f"\nInterval {start} to {start+128000}")
        section = [r for r in data if r["start"] == start]
        for w in (.9875, .98945, .98985):
            regular([r for r in section if r["w"] == w])
        print("  Edge   R   q    amplitude     gap      order   line/F(A)  sink/F(A)  next/F(A)")
        for r in section:
            if r["w"] == EDGE:
                ratios = "  ".join(f'{r[k]/r["forecast"]:10.5g}' for k in ("line", "sink", "higher"))
                print(f'       {r["width"]:4.0f}  {r["quadrant"]:.0f}     {r["amplitude"]:.4f}  '
                      f'{r["distance"]:+.3e}   {r["order"]:.0f}   {ratios}')


if __name__ == "__main__":
    report()
