"""292. A static ring of square frequencies and a masked detector."""
from cmath import exp
import csv
from math import cos, fsum, sin, tau
from pathlib import Path

HERE = Path(__file__).resolve().parent
SIZES = range(2, 102)
OFFSETS = {"ideal": 0, "early12": -1/12, "late12": 1/12,
           "early4": -1/4, "early2": -1/2, "early1": -1}


def squares(count):
    return [k*k for k in range(-(count//2), (count+1)//2)]


def point(frequencies, x):
    return abs(sum(exp(-1j*tau*q*x) for q in frequencies))**2 / len(frequencies)


def box(frequencies, center, radius):
    """Average intensity by integrating each pair over a uniform interval."""
    n = len(frequencies)
    def term(q):
        angle = tau*q*radius
        return cos(tau*q*center)*sin(angle)/angle if q else 1
    return fsum(term(j-k) for j in frequencies for k in frequencies)/n


def expose(n):
    sites = [a/n for a in range(1, n)]
    modes = squares(n)
    images = {}
    for name, u in OFFSETS.items():
        points = [point(modes, x + u/n**2) for x in sites]
        images[name] = max(points)
        if name == "ideal":
            images["first"] = points[0]
        if name == "early1":
            edge = points[0] if n % 4 == 3 else points[-1]
    images["pure"] = max(point([n], x) for x in sites)
    images["cap5"] = max(point(squares(min(n, 5)), x) for x in sites)
    images["cycle"] = sum(j == k for j in modes for k in modes)/n
    if n <= 31:
        images["box12"] = max(box(modes, x, 1/(12*n*n)) for x in sites)
        images["box1"] = max(box(modes, x, 1/(n*n)) for x in sites)
    return images, edge


def save(file, header, rows):
    with (HERE/file).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def main():
    trials = {n: expose(n) for n in SIZES}
    # Reference labels enter only after the wave calculations.
    composites = {j*k for j in SIZES for k in range(2, 101//j+1)}
    settings = [*OFFSETS, "first", "pure", "cap5", "cycle", "box12", "box1"]
    strip, scores = [], []
    for n, (peaks, _) in trials.items():
        bits = []
        for name in settings:
            if name not in peaks:
                bits.append("")
                continue
            p = peaks[name]
            if abs(p-1.5) <= 2e-8:
                assert (name, n, p) == ("cycle", 4, 1.5), (name, n, p)
            bits.append(int(p > 1.5))
        strip.append([n, int(n in composites), *bits])

    def summarize(name, lo, hi):
        prime = [trials[n][0][name] for n in range(lo, hi+1) if n not in composites]
        other = [trials[n][0][name] for n in range(lo, hi+1) if n in composites]
        error = ""
        if name == "early1" and lo == 67:
            error = f"{max(abs(trials[n][1]-2) for n in range(lo, hi+1) if n not in composites):.10f}"
        scores.append([name, lo, hi, len(prime), sum(v > 1.5 for v in prime),
                       len(other), sum(v <= 1.5 for v in other),
                       f"{max(prime):.10f}", f"{min(other):.10f}", error])

    for name in settings:
        summarize(name, 2, 31 if name.startswith("box") else 101)
    for lo, hi in ((2, 31), (17, 101), (67, 101)):
        summarize("early1", lo, hi)
    summarize("cap5", 31, 101)
    save("strip.csv", ["n", "composite", *settings], strip)
    save("shutters.csv", "setting lo hi primes prime_lit composites composite_dark "
         "prime_high composite_low edge_error".split(), scores)
    print("292 saved", len(strip), "labels and", len(scores), "comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
