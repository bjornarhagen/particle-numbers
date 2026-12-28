"""One preparation, six answers. Run with Python 3.10 or later."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from lane import freeze, contacts
from sweep import SIX, check, install, movie

def capture(left, right):
    # All centers zero. Archive every channel before selecting a view.
    rows, pairs = movie(install(left, 0), install(right, 0))
    check(pairs == 64 * (len(left)+1) * (len(right)+1), pairs)
    return {key: tuple(hits) for key, hits in rows.items()}


def check_bursts():
    """Separate output ring, measured before cancelling each arriving group."""
    marks = ((4, 1),) * 64
    births = defaultdict(Counter)
    for time, position, sign in contacts(freeze(marks, marks), (2, 3)):
        # Keep the precise position here, before writing to an integer cell.
        check((8*time) % 1 == (8*position) % 1 == 0, (time, position))
        births[int(16*time)][int(16*position), sign] += 1

    # At relative speed two, sixteenths resolve meetings on this eighth grid.
    state = Counter()
    groups = []
    for tick in range(24*16 + 1):
        moved = Counter()
        for place, net in state.items():
            if net:
                moved[(place + (1 if net > 0 else -1)) % (16*16)] += net
        if tick in births:
            waiting = sum(abs(n) for n in moved.values())
            arriving = sum(births[tick].values())
            groups.append((F(tick, 16), waiting, arriving))
            for (place, sign), count in births[tick].items():
                moved[place] += sign*count
        state = moved

    check(not any(state.values()), state)
    check(groups[-1] == (F(123, 8), 8192, 8192), groups)
    check(sum(n for _, _, n in groups) == 16640, groups)
    check(max(n for _, _, n in groups) == 8192, groups)
    check(max(w+n for _, w, n in groups) == 16384, groups)
    print("Time, waiting, arriving:", [(str(t), w, n) for t, w, n in groups])

def main():
    bank = capture((1, -1, 1), (-1, -1))
    count = sum(map(len, bank.values()))
    check(len(bank) == 16 and count == 266, count)
    print("Stored", count, "hits across", len(bank), "label pairs")
    print("Labels   Reading   Total   Records")
    values = []
    for key, name in zip(SIX, ("a", "b", "a+b", "a-b", "b-a", "ab"), strict=True):
        hits = bank[key]
        pair = sum(h.sign for h in hits), len(hits)
        print(f"{str(key):9}{name:7}{pair[0]:6}{pair[1]:10}")
        values.append(pair)
    check(values == [(1,3), (-2,2), (-1,29), (3,33), (-3,35), (-2,6)], values)

    product = capture((1,), (-1,))[1,1]
    check([(h.tick, h.sign) for h in product] == [(126,-1)], product)
    print("One product hit at", F(product[0].tick, 8), "with sign", product[0].sign)
    print("Sampling only integer times gives", sum(h.sign for h in product if h.tick % 8 == 0))

    # Each half sees the wrong channel for this timed switch.
    both = capture((1,), (1,))
    early, late = both[2,-2], both[-2,2]
    check([h.tick for h in early] == [124] and [h.tick for h in late] == [4], (early, late))
    mixed = sum(h.sign for h in early if h.tick < 64) + sum(h.sign for h in late if h.tick >= 64)
    check(mixed == 0, mixed)
    print("First half of a and second half of b give 0. Each full view gives 1.")


if __name__ == "__main__":
    main()
    check_bursts()
