"""Prescribe event order by interpolation. Generate with python run.py 194."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate, combinations
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent


def write(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as dest:
        out = csv.writer(dest, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def walks(n):
    if n > 6:
        yield "+"*n+"-"*(n+1)
        yield "-"*(n+1)+"+"*n
        yield "-+"*n+"-"
        return
    for up in combinations(range(2*n+1), n):
        yield "".join("+" if j in up else "-" for j in range(2*n+1))


@lru_cache(maxsize=16)
def basis(n):
    # Lagrange basis multiplied by (2n)!.
    rows = []
    for j in range(-n, n+1):
        q = [(-1)**(n-j)*comb(2*n, n+j)]
        for k in range(-n, n+1):
            if k != j:
                q = [b-k*a for a, b in zip(q+[0], [0]+q, strict=True)]
        rows.append(q)
    return rows


def interpolate(n, values):
    denom = factorial(2*n)
    return [F(sum(x*y for x, y in zip(row, values, strict=True)), denom)
            for row in zip(*basis(n))]


def at(c, x):
    value = F(0)
    for coefficient in reversed(c):
        value = x*value+coefficient
    return value


def encode(values):
    return " ".join(map(str, values))


def experiment(n, word):
    labels = list(range(-n, n+1))
    available = {symbol: [] for symbol in "+-"}
    for j in labels:
        available["+" if (n-abs(j)) % 2 else "-"].append(j)
    chosen = [available[letter].pop(0) for letter in word]
    ranks = [chosen.index(j)+1 for j in labels]
    coefficients = interpolate(n, ranks)
    evaluated = {j: at(coefficients, j) for j in labels}
    restored = sorted(labels, key=evaluated.get)
    heights = list(accumulate((1 if x == "+" else -1 for x in word), initial=0))
    exact = all(evaluated[j] == ranks[n+j] for j in labels)
    main = (n, word, encode(chosen), encode(coefficients), encode(restored),
            min(heights), max(heights), int(exact))

    reverse = sorted(labels, key=lambda j: -evaluated[j])
    reduced = sorted(labels, key=lambda j: evaluated[j]/8)
    even = interpolate(n, [j*j for j in labels])
    ties = [at(even, j) for j in labels]
    ok = (not any(even[1::2]) and ties == ties[::-1] and len(set(ties)) == n+1)
    controls = ("order", n, word, encode(reverse), encode(reduced), encode(even),
                "", "", int(ok and reverse == chosen[::-1] and reduced == chosen))
    return main, controls


def run():
    results, controls = [], []
    for n in [*range(7), 12, 32]:
        for word in walks(n):
            main, test = experiment(n, word)
            results.append(main)
            controls.append(test)
    for j in range(4, 9):
        p = F(j, 4)
        controls.append(("power", p, "", "", "", "", p-1, 2-p, int(1 < p < 2)))
    write("words", "N steps assigned coefficients recovered minimum maximum exact", results)
    write("controls", "test value steps negated reduced ties derivative_gap time_gap passed", controls)


if __name__ == "__main__":
    run()
