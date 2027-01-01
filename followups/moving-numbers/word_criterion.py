"""Count possible sums of signed place values under two shared integer readings."""
from itertools import product


def count(p,q,n):
    states={0}
    for i in range(n):
        a=p**i*q**(n-1-i)
        states|={s+a for s in states}
    return len(states)


if __name__=="__main__":
    passed=0
    for p,q in product(range(-6,7),repeat=2):
        ok=p*q!=0 and abs(p)!=abs(q)
        for n in range(2,11):
            assert (count(p,q,n)==2**n)==ok
        passed+=ok
    print("integer pairs, passing pairs, lengths",169,passed,9)
