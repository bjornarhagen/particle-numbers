"""Check paired arrivals, a linear response and the two signed loop arcs."""
import csv
from fractions import Fraction as F
from pathlib import Path

BASE = Path(__file__).resolve().parent
SOURCE = BASE/"rays.csv"
if not SOURCE.exists():
    SOURCE = BASE.parent/"299-transient"/"rays.csv"


def path_controls():
    with SOURCE.open(newline="") as file:
        r = next(csv.DictReader(file))
    assert int(r["l"]) == 0
    assert int(r["low"]) > 125000 and int(r["opposite_low"]) > 1000000

    q = F(13, 16)
    for t in (2, 6):  # positions and times in units of pi
        jumps = {0: 0, 4: 0}
        total = 0
        for p in (2, -2):
            arrivals = set()
            for direction in (1, -1):
                origin = (p+direction*t) % 8
                arrivals.add(origin)
                # The cosine integral is a difference of sines of
                # integer multiples of pi at both ends of every path.
                assert (p+direction*t) % 2 == p % 2 == 0
                jumps[origin] -= q/4
                total += q/4
            assert arrivals == {0, 4}
        assert list(jumps.values()) == [-F(13, 32)]*2
        assert total == q

    for n in (64, 256, 1024, 4096):
        for t in (2, 6, 10):
            assert n*t % 2 == 0  # free solution has sin(NT)=0 and cos(NT)=1
            w_hi = n+q/(2*n)
            x_hi = q*t*F(22, 7)/(2*n)
            assert 0 < x_hi < F(32, 2*n) <= F(1, 4)
            lower = q*2*n*n/(w_hi*(w_hi+n))*(1-x_hi*x_hi/6)
            upper = q*2*n*n/(n*(n+n))
            assert q-F(40, n*n) < lower < upper == q


def model(delta, gap, count):
    b, c = 1, 1+gap
    eta = gap/4
    if not count:
        return "", "", c, 0
    target = 1 if count > 0 else -1
    x = -target
    path = [(x, b)]
    partner = [-c]
    assert F(4096, 16) > 1+3*8
    speeds = []
    for repeat in range(abs(count)):
        for height in (-eta, eta):
            sign = target if height < 0 else -target
            # sigma=+1 has negative Q before rotation.
            sigma = -sign*delta
            f = height-b
            velocity = F(1, 4)-8*sigma*f-delta*4096*sigma*f*f
            assert F(1, 4) < abs(f) < 3 and velocity*sign > 0
            speeds.append(velocity)
            path.append((x, b+f))
            partner.append(-c-f)
            x += velocity*F(2, abs(velocity))
            assert x == sign
            path.append((x, b+f))
    path.append(path[0])
    assert all(y < 0 for y in partner)
    assert max(partner)+gap > 0 and min(partner)+gap < 0
    clearance = -max(partner)
    assert clearance == 3*eta
    turns = sum(1 if u > x else -1
                for (x, y), (u, v) in zip(path, path[1:])
                if x*u < 0 and y == v < 0)
    assert turns == count
    return speeds[0], speeds[1], clearance, turns


def main():
    path_controls()
    with (BASE/"controls.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("rotation gap m lower_speed upper_speed clearance winding_added".split())
        for delta in (1, -1):
            for power in (4, 20, 80):
                gap = F(1, 1 << power)
                for m in range(-4, 5):
                    writer.writerow([delta, gap, m, *model(delta, gap, m)])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
