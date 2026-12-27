"""Forecast an eventual turn from two Fourier modes and a bound on the rest."""
import csv
from fractions import Fraction as F
from math import ceil, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = 2**80
Q = 2**128
BETA = F(1, 2**32)
DELTA = F(1, 2**42)
CENTERS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def multiply(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def forecast(mean, first, second, primitive_bound):
    """Use pairs (real, imaginary) of rationals. Return None if undecided.

    The last input bounds the normalized L^3 norm of a primitive in x of
    the part above mode two. The other inputs use theta=x/4 and exp(-ik theta).
    """
    if not 0 <= primitive_bound <= DELTA:
        return None
    x, y = map(F, first)
    n = x*x + y*y
    if not n:
        return None
    # exp(-2is) = -conj(c1)^2 / |c1|^2
    rotation = ((y*y-x*x)/n, 2*x*y/n)
    u, v = multiply(tuple(map(F, second)), rotation)
    for a, b in CENTERS:
        distance = (-2*v-a)**2 + (2*u-b)**2
        # The remaining comparison is between a positive number and 4 sqrt(n).
        if (F(mean)**2 + 2*n + 2 + distance/2 - BETA**2)**2 <= 16*n:
            return -a
    return None


def controls():
    for phase in [(1, 0), (0, 1), (F(3, 5), F(4, 5))]:
        first = multiply((0, -1), phase)
        double = multiply(phase, phase)
        for a, b in CENTERS:
            for shift in [F(0), BETA/2, 2*BETA]:
                second = multiply((F(b, 2), -(a+shift)/2), double)
                prediction = forecast(0, first, second, DELTA)
                assert prediction == (-a if shift <= BETA else None)
            for k in (2**40, 2**80, 2**120):
                second = multiply((F(b, 2), -F(a, 2)), double)
                high = (0, -k*DELTA/8)
                powers = [2*(x*x+y*y) for x, y in (first, second, high)]
                assert powers == [2, F(1, 2), k*k*DELTA**2/32]
                assert 4*sum(powers) == 10 + k*k*DELTA**2/8
                assert forecast(0, first, second, DELTA) == -a


def source(number, folder, stem):
    path = HERE / f"{stem}{number}.csv"
    if not path.is_file():
        path = HERE.parent / folder / f"{stem}.csv"
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["id"] == "2":
                yield row


def reference(number, folder, end):
    steps = []
    scale = 256*S**3*lcm(*range(1, 50))
    for row in source(number, folder, "steps"):
        assert int(row["step"]) == len(steps)+1
        upper, lower = (F(int(row[k]), S*S) for k in ("upper", "lower"))
        integral = F(int(row["integral"]), scale)
        assert 0 <= lower <= upper <= 36 and integral >= 0
        bound = max(F(53, 16)-lower+F(1, 64), 3*(upper+F(1, 64))-F(53, 16))
        q = max(F(0), bound/3-F(1, 4))/128
        assert q < 1
        steps.append((((1+q)/(1-q))**4, integral))
        if len(steps) == end:
            break
    assert len(steps) == end
    target, = [r for r in source(number, folder, "targets") if int(r["step"]) == end]
    root = int(target["root80"])
    assert (root-1)**2 < F(int(target["J"]), 16*S*S) <= root**2
    if number == 156:
        assert int(target["margin"])*4096 > 5*S
    else:
        assert target["passes"] == "1"
    return steps, F(root, S)


def attempt(steps, root, j):
    delta = F(1, 2**j)
    assert 1144*delta**2 < F(1, 2000)
    y = BETA
    decay = F(1)
    for n, (growth, residual) in enumerate(steps, 1):
        t = F(n-1, 16)
        h = 147*(delta + 88*(t+13)*delta**2)*decay
        y = F(ceil(Q*growth*(y + residual + h/16)), Q)
        if y*4096 >= 1:
            return n, int(y*Q), "", "norm"
        decay *= F(64, 65)
    work = 147**2*(2*delta**2 + 60*88*delta**3 + 458*88**2*delta**4)
    energy = F(88, 7)*((root+6*y)**2 + work)
    status = "pass" if energy < F(937, 1000) else "energy"
    return n, int(y*Q), ceil(energy*10**6), status


def rows():
    controls()
    for number, folder, end in ((156, "156-persist", 192), (167, "167-power", 160)):
        steps, root = reference(number, folder, end)
        passed = False
        for j in range(12, 49):
            outcome = attempt(steps, root, j)
            assert not passed or outcome[-1] == "pass"
            passed = outcome[-1] == "pass"
            yield (number, j, *outcome)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with (HERE / "bounds.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["reference", "j", "step", "Y128", "energy_millionths", "status"])
        writer.writerows(rows())
