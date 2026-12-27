"""388. Choose half-block intervals on a 72-block ring with a hidden origin."""
from functools import cache, lru_cache
from itertools import combinations, product
from pathlib import Path
import csv


HERE = Path(__file__).resolve().parent
WORDS = (
    "000110111111001110001001111110001110110001001110001001000000001110110110",
    "001101111110001110010001101110001101100000001110010010000010011111101110",
)
BASE = "011101001101100100000111"
ALL = (1 << 144) - 1
C = (1 << 72) - 1
D = ALL ^ C


def inputs():
    rows = []
    for text, sign in zip(WORDS, (1, -1)):
        marks = [(3*k+sign*h) % 72 for k, v in enumerate(BASE) if v == "1"
                 for h in (0, 1, 17)]
        assert len(marks) == len(set(marks)) == 36
        assert text == "".join("1" if i in marks else "0" for i in range(72))
        for j in range(72):
            rows.append(int((text[j:]+text[:j])[::-1], 2))
    assert len(set(rows)) == 144
    for h, r, u, v in [(1, 2, -5, 6), (17, 1, 0, -5), (18, 0, 0, -6)]:
        for i in range(72):
            left, right = WORDS[0][i], WORDS[1][(i-h) % 72]
            if i % 3 == r:
                assert left == BASE[(i//3+u) % 24] and right == BASE[(i//3+v) % 24]
            else:
                assert left == right
    questions = [sum((row >> p & 1) << i for i, row in enumerate(rows)) for p in range(72)]
    assert all(q.bit_count() == 72 for q in questions)
    return rows, questions


def pool():
    # Each choice of k covers some of the 72 (gap, translation) requirements.
    covered = [sum(1 << (24*j+i) for j, gap in enumerate((5, 6, 11))
                   for i in range(24) if BASE[(k+i) % 24] != BASE[(k+i+gap) % 24])
               for k in range(24)]
    for t in range(1, 8):
        good = []
        for tail in combinations(range(1, 24), t-1):
            mask = covered[0]
            for k in tail:
                mask |= covered[k]
            if mask == C:
                good.append((0, *tail))
        if good:
            shifts = sorted({tuple(sorted((i+k) % 24 for k in s))
                             for s in good for i in range(24)})
            assert [s for s in shifts if s[0] == 0] == good
            return t, good, shifts
    return 8, [], []


def fixed(task, rows, t, first, shifts):
    # One bit per unordered pair of states requiring different answers.
    diffs = [rows[a] ^ rows[b] for a, b in combinations(range(144), 2)
             if task == 2 or a < 72 <= b]
    assert len(diffs) == (5184 if task == 1 else 10296) and all(diffs)
    full = (1 << len(diffs))-1
    same = [sum(1 << i for i, diff in enumerate(diffs) if not (diff >> p & 1))
            for p in range(72)]

    @lru_cache(maxsize=4096)
    def keep(s, r):
        pairs = full
        for k in s:
            pairs &= same[3*k+r]
        return pairs

    lower = 3*t
    capped = not first
    for i, (a, b, c) in enumerate(product(first, shifts, shifts)):
        if i == 2_000_000:
            capped = True
            break
        if not (keep(a, 0) & keep(b, 1) & keep(c, 2)):
            positions = sorted(3*k+r for r, s in enumerate((a, b, c)) for k in s)
            return lower, False, dict(enumerate(positions, 1))
    if not capped:
        lower += 1
    remaining = full
    positions = []
    while remaining:
        p = min(range(72), key=lambda p: (remaining & same[p]).bit_count())
        positions.append(p)
        assert remaining & same[p] != remaining
        remaining &= same[p]
    return lower, capped, dict(enumerate(sorted(positions), 1))


def split(s, q):
    marked = s & q
    return s ^ marked, marked


def fixed_scores(questions):
    best = {1: [72], 2: [1]}
    for d in range(1, 5):
        mask_score = joint_score = 0
        for tail in combinations(range(1, 72), d-1):
            groups = [ALL]
            for p in (0, *tail):
                groups = [a for s in groups for a in split(s, questions[p]) if a]
            mask_score = max(mask_score, sum(max((s & C).bit_count(), (s & D).bit_count())
                                             for s in groups))
            joint_score = max(joint_score, len(groups))
        best[1].append(mask_score)
        best[2].append(joint_score)
    return best


def solved(task, s):
    return s.bit_count() <= 1 if task == 2 else not (s & C and s & D)


def adaptive_scores(task, questions):
    def leaf(s):
        if task == 2:
            return int(bool(s))
        return max((s & C).bit_count(), (s & D).bit_count())

    @cache
    def value(s, d):
        n = s.bit_count()
        if solved(task, s):
            return n
        best = 0
        limit = n if task == 1 else min(n, 1 << d)
        for q in questions[:1] if s == ALL else questions:
            a, b = split(s, q)
            if not a or not b:
                continue
            score = leaf(a)+leaf(b) if d == 1 else value(a, d-1)+value(b, d-1)
            best = max(best, score)
            if best == limit:
                break
        return best

    return [leaf(ALL)]+[value(ALL, d) for d in range(1, 5)]


def conflicts(task, s):
    n = s.bit_count()
    return n*(n-1)//2 if task == 2 else (s & C).bit_count()*(s & D).bit_count()


def ordered(task, questions, s):
    choices = []
    for p, q in enumerate(questions[:1] if s == ALL else questions):
        a, b = split(s, q)
        if a and b:
            choices.append((max(a.bit_count(), b.bit_count()),
                            conflicts(task, a)+conflicts(task, b), p, a, b))
    return sorted(choices)


class Capped(Exception):
    pass


def tree(task, questions, choose):
    actions = {}

    def descend(s, node):
        if solved(task, s):
            return
        p = choose(s, node.bit_length()-1)
        a, b = split(s, questions[p])
        assert a and b
        actions[node] = p
        descend(a, 2*node)
        descend(b, 2*node+1)

    descend(ALL, 1)
    return actions


def search(task, rows, questions, depth):
    # A successful last question makes all oriented rows agree on that bit.
    adjusted = [r ^ (C if i >= 72 else 0) for i, r in enumerate(rows)]
    memo = {}

    def one(s):
        i = (s & -s).bit_length()-1
        s &= s-1
        if task == 2:
            assert s.bit_count() == 1
            bits = rows[i] ^ rows[s.bit_length()-1]
        else:
            bits = C
            while s and bits:
                j = (s & -s).bit_length()-1
                bits &= ~(adjusted[i] ^ adjusted[j])
                s &= s-1
        return (bits & -bits).bit_length()-1 if bits else None

    def possible(s, h):
        if solved(task, s):
            return True
        if task == 2 and s.bit_count() > (1 << h):
            return False
        if h == 1:
            return one(s) is not None
        key = (s, h)
        if key not in memo:
            if len(memo) == 100_000:
                raise Capped
            memo[key] = None
            for _, _, p, a, b in ordered(task, questions, s):
                if a.bit_count() < b.bit_count():
                    a, b = b, a
                if possible(a, h-1) and possible(b, h-1):
                    memo[key] = p
                    break
        return memo[key] is not None

    if possible(ALL, depth):
        return tree(task, questions, lambda s, d: one(s) if depth-d == 1 else memo[s, depth-d])
    return None


def adaptive(task, rows, questions, scores, fixed_policy):
    lower = max((d+1 for d, score in enumerate(scores) if score < 144), default=0)
    if task == 2:
        lower = max(lower, 8)
    capped = False
    for depth in range(lower, 9):
        try:
            witness = search(task, rows, questions, depth)
        except Capped:
            capped = True
            continue
        if witness is not None:
            return lower, capped, witness
        lower = depth+1

    def from_fixed(s, _):
        return next(p for p in fixed_policy.values() if all(split(s, questions[p])))

    greedy = tree(task, questions, lambda s, d: ordered(task, questions, s)[0][2])
    sequence = tree(task, questions, from_fixed)
    return lower, capped, min((greedy, sequence), key=lambda moves: max(moves).bit_length())


def validate(task, mode, policy, questions):
    assert policy and all(0 <= p < 72 for p in policy.values())
    if not mode:
        assert sorted(policy) == list(range(1, len(policy)+1))
        moves = [policy[i] for i in sorted(policy)]
        assert moves == sorted(set(moves))
        groups = [ALL]
        for p in moves:
            groups = [z for s in groups for z in split(s, questions[p]) if z]
        assert sum(s.bit_count() for s in groups) == 144
        assert all(solved(task, s) for s in groups)
        return len(policy)
    visited = set()

    def visit(s, node, path):
        if solved(task, s):
            assert node not in policy
            return s
        assert node in policy
        visited.add(node)
        p = policy[node]
        assert not (path >> p & 1)
        a, b = split(s, questions[p])
        assert a and b
        return visit(a, 2*node, path | 1 << p) | visit(b, 2*node+1, path | 1 << p)

    assert visit(ALL, 1, 0) == ALL and visited == set(policy)
    return max(policy).bit_length()


def generate():
    rows, questions = inputs()
    t, first, shifts = pool()
    best = fixed_scores(questions)
    scores, policies = [], []
    for task in (1, 2):
        f = fixed(task, rows, t, first, shifts)
        dynamic = adaptive_scores(task, questions)
        a = adaptive(task, rows, questions, dynamic, f[2])
        for mode, (lower, capped, actions) in enumerate((f, a)):
            hits = dynamic if mode else best[task]
            assert hits == sorted(hits) and all(x <= y for x, y in zip(best[task], dynamic))
            if task == 1:
                assert hits[:4] == [72, 72, 72, 84]
            else:
                assert all(x <= min(2**d, scores[mode][2+d]) for d, x in enumerate(hits))
            upper = validate(task, mode, actions, questions)
            assert lower <= upper <= 72
            broken = actions.copy()
            if mode:
                del broken[max(actions)]
            else:
                # A greedy fallback can end with a redundant position after sorting.
                tests = sum(1 << p for p in actions.values())
                unique = next(bits for i, j in combinations(range(144), 2)
                              if task == 2 or i < 72 <= j
                              if (bits := (rows[i] ^ rows[j]) & tests).bit_count() == 1)
                broken = dict(enumerate((p for p in actions.values() if unique != 1 << p), 1))
            for damaged in ({}, {**actions, 1: 72}, broken):
                try:
                    validate(task, mode, damaged, questions)
                except AssertionError:
                    continue
                raise AssertionError("Accepted an invalid policy")
            scores.append([task, mode, *hits, t, lower, upper, int(capped)])
            policies.extend([task, mode, i, actions[i]] for i in sorted(actions))
            print("388", scores[-1], flush=True)
    return scores, policies


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    scores, policies = generate()
    for name, header, data in (
        ("scores", "question adaptive d0 d1 d2 d3 d4 t lower upper capped", scores),
        ("policies", "question adaptive node position", policies),
    ):
        with (HERE/(name+".csv")).open("w", newline="", encoding="ascii") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(data)
