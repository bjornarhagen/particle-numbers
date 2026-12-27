"""388. Recompute the guarantees and follow every policy from all hidden blocks."""
import argparse
from collections import Counter
import csv
from functools import cache, lru_cache
from itertools import combinations, islice
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SEED = "011101001101100100000111"
RING = (1 << 72)-1
START = RING, RING
EMPTY = 0, 0


def states():
    c = "".join(SEED[k]*2+SEED[k-5] for k in range(24))
    d = "".join(SEED[k]+SEED[(k+6) % 24]+SEED[(k+1) % 24] for k in range(24))
    assert c == "000110111111001110001001111110001110110001001110001001000000001110110110"
    assert d == "001101111110001110010001101110001101100000001110010010000010011111101110"
    for h, residue, shift, gap in [(1, 2, -5, 11), (17, 1, -5, 5), (18, 0, -6, 6)]:
        for i in range(72):
            j = i//3+shift
            mismatch = i % 3 == residue and SEED[j % 24] != SEED[(j+gap) % 24]
            assert (c[i] != d[i-h]) == mismatch
    words = [sum(int(text[(p+j) % 72]) << j for j in range(72))
             for text in (c, d) for p in range(72)]
    assert len(set(words)) == 144 and all(w.bit_count() == 36 for w in words)
    # Addition of the question offset and origin index is commutative.
    return words, list(zip(words[:72], words[72:]))


def lower_bound():
    changes = [set(j for j in range(24) if SEED[j] != SEED[(j+g) % 24])
               for g in (11, 5, 6)]
    for t in range(1, 8):
        pool = set()
        for rest in combinations(range(1, 24), t-1):
            translates = []
            for j in range(24):
                s = {(i+j) % 24 for i in (0, *rest)}
                if any(s.isdisjoint(delta) for delta in changes):
                    break
                translates.append(tuple(sorted(s)))
            else:
                pool.update(translates)
        if pool:
            return t, sorted(pool)
    return 8, []


def fixed_policy(q, words, t, sets):
    # Encode pairs already distinguished by a question.
    pairs = [(a, b) for a in range(144) for b in range(a)
             if q == 2 or (b < 72 <= a)]
    all_pairs = (1 << len(pairs))-1
    probes = []
    for p in range(72):
        bits = [w >> p & 1 for w in words]
        probes.append(int("".join("1" if bits[a] != bits[b] else "0" for a, b in pairs), 2))

    @lru_cache(maxsize=8192)
    def separates(residue, s):
        result = 0
        for i in s:
            result |= probes[3*i+residue]
        return result

    triples = ((s, t1, u) for s in sets if not s[0] for t1 in sets for u in sets)
    for trio in islice(triples, 2_000_000):
        if (separates(0, trio[0]) | separates(1, trio[1]) | separates(2, trio[2])) == all_pairs:
            return 3*t, 0, sorted(r+3*j for r, s in enumerate(trio) for j in s)
    capped = not sets or next(triples, None) is not None
    used = []
    covered = 0
    while covered != all_pairs:
        p = max(range(72), key=lambda i: (covered | probes[i]).bit_count())
        assert p not in used
        used.append(p)
        covered |= probes[p]
    return 3*t+int(not capped), int(capped), sorted(used)


def fixed_scores(words):
    labels, origins = [72], [1]
    for d in range(1, 5):
        least, most = 72, 1
        for tail in combinations(range(1, 72), d-1):
            mask = 1+sum(1 << p for p in tail)
            a = Counter(w & mask for w in words[:72])
            b = Counter(w & mask for w in words[72:])
            least = min(least, (a & b).total())
            most = max(most, len(a.keys() | b.keys()))
        labels.append(144-least)
        origins.append(most)
    return labels, origins


def size(state):
    return state[0].bit_count()+state[1].bit_count()


def errors(q, state):
    if q == 1:
        return min(state[0].bit_count(), state[1].bit_count())
    return max(0, size(state)-1)


def answers(state, query):
    a, b = state
    x, y = query
    return (a & ~x, b & ~y), (a & x, b & y)


def adaptive_scores(q, probes):
    @cache
    def loss(state, h):
        result = errors(q, state)
        minimum = max(0, size(state)-2**h) if q == 2 else 0
        for probe in probes[:1] if state == START else probes:
            if result == minimum:
                break
            left, right = answers(state, probe)
            if left == EMPTY or right == EMPTY:
                continue
            if h == 1:
                result = min(result, errors(q, left)+errors(q, right))
            else:
                result = min(result, loss(left, h-1)+loss(right, h-1))
        return result

    return [144-loss(START, h) if h else 144-errors(q, START) for h in range(5)]


def options(q, state, probes):
    def pairs(group):
        if q == 1:
            return group[0].bit_count()*group[1].bit_count()
        n = size(group)
        return n*(n-1)//2

    choices = []
    for p in range(1 if state == START else 72):
        a, b = answers(state, probes[p])
        if a == EMPTY or b == EMPTY:
            continue
        if size(a) < size(b):
            a, b = b, a
        choices.append((-size(b), pairs(a)+pairs(b), p, a, b))
    return sorted(choices)


def final_query(q, state, words):
    if q == 2:
        assert size(state) == 2
        bits = 0
        for i, subset in enumerate(state):
            while subset:
                j = subset.bit_length()-1
                bits ^= words[72*i+j]
                subset ^= 1 << j
    else:
        # Candidate mask for answers C blank / D mark, and the opposite.
        cd = dc = RING
        a, b = state
        while a and (cd | dc):
            index = a.bit_length()-1
            cd &= ~words[index]
            dc &= words[index]
            a ^= 1 << index
        while b and (cd | dc):
            index = b.bit_length()-1
            cd &= words[index+72]
            dc &= ~words[index+72]
            b ^= 1 << index
        bits = cd | dc
    return (bits & -bits).bit_length()-1


class StopSearch(Exception):
    pass


def recover(q, probes, choose):
    frontier = [(1, START)]
    moves = {}
    while frontier:
        node, state = frontier.pop()
        if not errors(q, state):
            continue
        p = choose(state, node)
        assert 0 <= p < 72
        moves[node] = p
        for answer, group in enumerate(answers(state, probes[p])):
            assert group != EMPTY
            frontier.append((2*node+answer, group))
    return moves


def test(q, words, probes, depth):
    calls = 0

    def feasible(s, h):
        if not errors(q, s):
            return True
        if q == 2 and size(s) > 2**h:
            return False
        return action(s, h) >= 0 if h > 1 else final_query(q, s, words) >= 0

    @cache
    def action(state, h):
        nonlocal calls
        calls += 1
        if calls > 100_000:
            raise StopSearch
        for _, _, p, larger, smaller in options(q, state, probes):
            if feasible(larger, h-1) and feasible(smaller, h-1):
                return p
        return -1

    def choose(s, node):
        remaining = depth+1-node.bit_length()
        return action(s, remaining) if remaining > 1 else final_query(q, s, words)

    if feasible(START, depth):
        return recover(q, probes, choose)
    return None


def adaptive_policy(q, words, probes, scores, positions):
    lower = 8 if q == 2 else sum(points < 144 for points in scores)
    capped = 0
    for depth in range(lower, 9):
        try:
            moves = test(q, words, probes, depth)
        except StopSearch:
            capped = 1
            continue
        if moves:
            return lower, capped, moves
        lower = depth+1

    def first_useful(state, node):
        return next(p for p in positions if EMPTY not in answers(state, probes[p]))

    greedy = recover(q, probes, lambda s, n: options(q, s, probes)[0][2])
    fixed = recover(q, probes, first_useful)
    if max(fixed).bit_length() < max(greedy).bit_length():
        return lower, capped, fixed
    return lower, capped, greedy


def replay(q, mode, moves, words):
    assert moves and all(i > 0 and 0 <= p < 72 for i, p in moves.items())
    if not mode:
        assert sorted(moves) == list(range(1, len(moves)+1))
        positions = [moves[i] for i in sorted(moves)]
        assert positions == sorted(set(positions))
    targets = {}
    seen = {i: set() for i in moves}
    labels = {i: set() for i in moves}
    depth = 0
    for index, word in enumerate(words):
        node, used = 1, set()
        target = index if q == 2 else index//72
        while True:
            ix = node if mode else len(used)+1
            if ix not in moves:
                break
            p = moves[ix]
            assert p not in used
            used.add(p)
            bit = word >> p & 1
            node = 2*node+bit
            seen[ix].add(bit)
            labels[ix].add(target)
        depth = max(depth, len(used))
        assert targets.setdefault(node, target) == target
    assert set(targets.values()) == set(range(144 if q == 2 else 2))
    assert all(seen.values())
    if mode:
        assert all(len(seen[i]) == 2 and len(labels[i]) >= 2 for i in moves)
    return depth


def damage_tests(q, mode, moves, words):
    shortened = dict(moves)
    del shortened[max(moves)]
    if not mode:
        for i in moves:
            shortened = dict(enumerate((p for j, p in moves.items() if j != i), 1))
            try:
                replay(q, 0, shortened, words)
            except AssertionError:
                break
        else:
            raise AssertionError("No essential fixed question")
    for bad in ({}, {**moves, 1: 72}, shortened):
        try:
            replay(q, mode, bad, words)
        except AssertionError:
            continue
        raise AssertionError("Failed damage test")


def read(name, fields):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        data = csv.reader(handle, strict=True)
        header = fields.split()
        assert next(data) == header
        rows = []
        for row in data:
            assert len(row) == len(header) and all(str(int(v)) == v for v in row)
            rows.append(tuple(map(int, row)))
    return rows


def predictions(scores):
    f, a, j, b = scores
    tests = {"feedback at four": a[6] > f[6], "joint at four": j[6] == 16,
             "four insufficient": a[6] < 144}
    for kind, row in [("fixed", f), ("adaptive", a)]:
        tests[kind+" above 7/12"] = row[6] > 84
        tests[kind+" below 3/4"] = row[6] < 108

    def equals(row, target):
        if row[8] == row[9]:
            return row[8] == target
        return None if row[8] <= target <= row[9] else False

    for label, fixed, adaptive, target in [("mask", f, a, 5), ("joint", j, b, 8)]:
        tests[label+" fixed 12"] = equals(fixed, 12)
        tests[label+" fixed 3t"] = equals(fixed, 3*fixed[7]) if fixed[7] < 8 else None
        tests[label+" adaptive "+str(target)] = equals(adaptive, target)
        tests[label+" fewer with feedback"] = (True if adaptive[9] < fixed[8] else
                                                False if adaptive[8] >= fixed[9] else None)
    print("Forecast misses", [name for name, hit in tests.items() if hit is False])
    print("Undecided forecasts", [name for name, hit in tests.items() if hit is None])


def main(details):
    scores = read("scores.csv", "question adaptive d0 d1 d2 d3 d4 t lower upper capped")
    policies = read("policies.csv", "question adaptive node position")
    assert len(scores) == 4
    words, probes = states()
    t, sets = lower_bound()
    fixed = fixed_scores(words)
    index = 0
    for q in range(1, 3):
        low, cap, positions = fixed_policy(q, words, t, sets)
        dynamic = adaptive_scores(q, probes)
        adaptive = adaptive_policy(q, words, probes, dynamic, positions)
        assert all(x <= y for x, y in zip(fixed[q-1], dynamic))
        for mode in (0, 1):
            if mode:
                lo, limited, computed = adaptive
                points = dynamic
            else:
                lo, limited, computed = low, cap, dict(enumerate(positions, 1))
                points = fixed[q-1]
            assert points == sorted(points)
            if q == 1:
                assert points[:4] == [72, 72, 72, 84]
            else:
                assert all(x <= 2**d and x <= scores[mode][d+2] for d, x in enumerate(points))
            expected = [(q, mode, i, p) for i, p in sorted(computed.items())]
            actual = policies[index:index+len(expected)]
            assert actual == expected
            index += len(expected)
            moves = {i: p for _, _, i, p in actual}
            high = replay(q, mode, moves, words)
            damage_tests(q, mode, moves, words)
            assert lo <= high <= 72
            row = scores[2*(q-1)+mode]
            assert row == (q, mode, *points, t, lo, high, limited)
            if details:
                print("388", row, "questions", len(moves), flush=True)
    assert index == len(policies)
    print("388 checked 4 rows and", index, "questions on all 144 states")
    predictions(scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
