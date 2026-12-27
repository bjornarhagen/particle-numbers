"""Check the bond ranks, storage, optimal overlaps and work by exact sums."""

import argparse
import csv
from math import comb, fsum, sqrt
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent


def table(filename, header):
    with (ROOT/filename).open(newline="") as handle:
        rows = csv.reader(handle)
        assert next(rows) == header.split()
        return [tuple(map(int, row)) for row in rows]


def retain(b, k, copies):
    denominator = b**k*copies
    used = value = 0
    # Add one weight class at a time. The final class can be split.
    for w in range(k+1):
        weight = (b-1)**(k-w)
        available = comb(k, w)*copies
        need = (99*denominator-100*value+100*weight-1)//(100*weight)
        take = min(available, need)
        used += take
        value += take*weight
        if 100*value >= 99*denominator:
            assert 100*(value-weight) < 99*denominator
            whole, left = divmod(value*10**6, denominator)
            return used, whole+int(left*2 >= denominator)
    raise AssertionError("weight classes did not sum to one")


def closed(m, k, b):
    """Recover the normalized entries directly from the final bit labels."""
    d = 2**m
    first_row = []
    for j in range(d):
        if j >= 2**k:
            first_row.append(0j)
        else:
            w = j.bit_count()
            first_row.append((-1j)**w*sqrt((b-1)**(k-w)/(d*b**k)))
    state = [[(-1 if (a & j).bit_count() % 2 else 1)*v
              for j, v in enumerate(first_row)] for a in range(d)]
    assert abs(fsum(abs(x)**2 for row in state for x in row)-1) < 1e-12
    modes = sum(x != 0 for row in state for x in row)
    columns = [d*abs(z)**2 for z in first_row]
    assert sum(x != 0 for x in columns) == 2**k
    # Distinct columns differ in a nonzero Walsh mask, hence orthogonal.
    for mask in range(1, 2**k):
        assert sum((a & mask).bit_count() % 2 for a in range(d)) == d//2
    return modes


def study(verbose):
    expected = []
    failures = []
    for m in range(4, 9, 2):
        d = 2**m
        for k in range(m+1):
            rank = 2**k
            modes = d*rank
            header = (d*d).bit_length()
            bits = header + modes*(header-1+2*64)
            blocked = 8*(4**k-1)//3 + 2*(m-k)*(4**k+1)
            interleaved = 8*k+4*(m-k)
            for b in (2, 16):
                assert closed(m, k, b) == modes
                nr, fr = retain(b, k, 1)
                nm, fm = retain(b, k, d)
                if b == 2:
                    assert nr == (99*rank+99)//100 and nm == (99*modes+99)//100
                elif k == 8 and not (nr < 64 and nm < modes//4):
                    failures.append((m, k, b, nr, nm))
                expected.append((m, k, b, d*d, modes, bits, rank, 2*d*rank, 4*m,
                                 blocked, interleaved, nr, nm, fr, fm))
                if verbose:
                    print(m, k, b, "r99, K99", nr, nm, "overlaps", fr, fm)
    head = ("m k b dense modes wave_bits rank factors pairs blocks interleaved "
            "r99 K99 F_rank F_modes")
    actual = table("tests.csv", head)
    for x, y in zip(actual, expected, strict=True):
        assert x == y, (x, y)
    assert len(actual) == 42
    print("552 exact records", len(actual), "missed forecasts", failures)


def controls(verbose):
    saved = table("controls.csv", "m k round position method writes ns")
    assert len(saved) == 243
    rows = iter(saved)
    for m in (4, 6, 8):
        n = 4**m
        for k in (0, m//2, m):
            work = ((k+m)*n, 2*(2**(m+k)-1), 4*(m+k)+4*(n-1)//3)
            elapsed = [[], [], []]
            for r in range(9):
                for index in range(3):
                    row = next(rows)
                    impl = (r+index) % 3
                    assert row[:-1] == (m, k, r, index, impl, work[impl])
                    assert row[-1] > 0
                    elapsed[impl].append(row[-1])
            if verbose:
                print(m, k, "writes", work, "reported ns",
                      [(min(g), median(g), max(g)) for g in elapsed])
    print("controls", len(saved), "logical work checked, times checked for structure only")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    study(details)
    controls(details)
