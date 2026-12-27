"""Independent finite-difference interpolation and event-sign checks."""
import argparse
import csv
from fractions import Fraction as R
from itertools import product
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent


def load(name):
    with (HERE/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def expected(n):
    if n <= 6:
        return {"".join(signs) for signs in product("-+", repeat=2*n+1) if signs.count("-") == n+1}
    return {"-"+"+-"*n, "+"*n+"-"*(n+1), "-"*(n+1)+"+"*n}


def newton(ordinates, n):
    # On the equally spaced grid, the jth coefficient is the jth forward difference / j!.
    terms = [0]*(2*n+1)
    scale = factorial(2*n)
    polynomial = [1]
    for j in range(2*n+1):
        weight = (scale//factorial(j))*ordinates[0]
        for k, value in enumerate(polynomial):
            terms[k] += value*weight
        ordinates = [y-x for x, y in zip(ordinates, ordinates[1:])]
        polynomial.append(0)
        for k in range(len(polynomial)-1, -1, -1):
            polynomial[k] = (n-j)*polynomial[k]+(polynomial[k-1] if k else 0)
    return [R(a, scale) for a in terms]


def ratios(line):
    return [R(x) for x in line.split()]


def signed_order(n, row, control):
    word = row["steps"]
    order = [int(x) for x in row["assigned"].split()]
    labels = list(range(-n, n+1))
    assert sorted(order) == labels
    height = high = low = 0
    for sign, j in zip(word, order, strict=True):
        assert sign == ("+" if (j+n) % 2 else "-")
        height += 1 if sign == "+" else -1
        low, high = min(height, low), max(height, high)
    assert (height, low, high) == (-1, int(row["minimum"]), int(row["maximum"]))
    for sign in ["+", "-"]:
        chosen = [j for j, symbol in zip(order, word, strict=True) if symbol == sign]
        assert chosen == sorted(chosen)
    coeff = ratios(row["coefficients"])
    assert coeff == newton([1+order.index(k) for k in labels], n)
    values = [sum(c*k**j for j, c in enumerate(coeff)) for k in labels]
    assert sorted(values) == list(range(1, 2*n+2))
    recovered = [values.index(rank)-n for rank in range(1, 2*n+2)]
    assert recovered == order == ratios(row["recovered"]) and row["exact"] == "1"
    assert ratios(control["negated"]) == order[::-1]
    assert ratios(control["reduced"]) == order
    assert [values[j+n]/8 for j in order] == [R(i, 8) for i in range(1, 2*n+2)]
    ties = ratios(control["ties"])
    assert ties == newton([k*k for k in labels], n) and not any(ties[1::2])
    assert control["passed"] == "1"


def check(detail):
    words, controls = load("words"), load("controls")
    others = {R(r["value"]): r for r in controls if r["test"] == "power"}
    assert set(others) == {R(i, 4) for i in range(4, 9)}
    assert len(controls) == len(words)+5
    for p, row in others.items():
        assert R(row["derivative_gap"]) == p-1 and R(row["time_gap"]) == 2-p
        assert int(row["passed"]) == (p not in (1, 2))
    control = {(int(r["value"]), r["steps"]): r for r in controls if r["test"] == "order"}
    expected_keys = {(n, word) for n in [*range(7), 12, 32] for word in expected(n)}
    assert len(words) == len(expected_keys) and set(control) == expected_keys
    assert {(int(r["N"]), r["steps"]) for r in words} == expected_keys
    for row in words:
        n = int(row["N"])
        signed_order(n, row, control[n, row["steps"]])
    if detail:
        for n in [*range(7), 12, 32]:
            print("194", n, len(expected(n)), "orders")
    print("194 verified", len(words), "interpolations and control values")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    ap = argparse.ArgumentParser()
    ap.add_argument("--details", action="store_true")
    check(ap.parse_args().details)
