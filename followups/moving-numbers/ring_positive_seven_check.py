"""Test the support and coordinate-line deductions by exhaustive partitions."""
from itertools import combinations


def groups(xs):
    if not xs:
        yield ()
        return
    for tail in groups(xs[1:]):
        yield ((xs[0],),)+tail
        for i,part in enumerate(tail):
            yield tail[:i]+((xs[0],)+part,)+tail[i+1:]


if __name__ == "__main__":
    for size in (4,5,6):
        minimum = 4 if size==6 else 3
        valid = [p for p in groups(list(range(size))) if min(map(len,p))>=minimum]
        assert len(valid)==1
    # In a plane where all nonzero vectors need at least four coordinates
    # among six, a line may be the kernel of at most two coordinates.
    patterns = 0
    for part in groups([0,1,2,3,4,5]):
        if max(map(len,part))>2 or (0,1) not in part:
            continue
        assert any(not any(i in pair and j in pair for pair in part)
                   for i,j in combinations(range(2,6),2))
        patterns += 1
    assert patterns==10
    print("group tests and coordinate kernel patterns",patterns)
