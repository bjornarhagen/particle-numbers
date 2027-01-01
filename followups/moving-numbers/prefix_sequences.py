"""List event sequences directly and look for a false completion."""
from itertools import permutations
from completion_order import families, self_timed


def direct(code):
    if (0,0) in code:
        return False
    for a,b in code:
        for order in set(permutations("A"*a+"B"*b)):
            for i in range(1,a+b):
                prefix=order[:i]
                if (prefix.count("A"),prefix.count("B")) in code:
                    return False
    return True


if __name__=="__main__":
    total=0
    for code in families():
        assert direct(code)==self_timed(code)
        total+=1
    print("sequence checks",total)
