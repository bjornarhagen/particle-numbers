"""Sum adjacent energy gaps and check every assignment inside a finite label window."""
from fractions import Fraction as F
from optical_ratios import signature


def gap(m,n):
    return sum(F(2*j+1,(j*(j+1))**2) for j in range(m,n))


if __name__ == "__main__":
    target = signature(2,range(3,9))
    ans = []
    for m in range(1,17):
        for n in range(m+1,17):
            positions = {gap(m,n)/gap(m,j):j for j in range(n+1,17)}
            if all(x in positions for x in target):
                ans.append((m,n,*(positions[x] for x in target)))
    assert ans==[tuple(range(2,9)),tuple(range(4,17,2))]
    print("all exact assignments with upper labels at most 16",ans)
