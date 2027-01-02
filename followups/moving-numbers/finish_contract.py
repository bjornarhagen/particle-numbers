"""Feed smaller finished traces as proper prefixes of larger ones."""
from itertools import product
from one_view import prepare, drops, weight


def below(x,y):
    return all(i<=j for i,j in zip(x,y))


def count_products(x,y):
    return all(below(a,b) for a,b in zip(prepare(x),prepare(y)))


if __name__=="__main__":
    checks=ties=0
    for x in product(range(4),repeat=4):
        for y in product(range(4),repeat=4):
            a,b=drops(x),drops(y)
            if below(x,y) and x!=y:
                assert count_products(x,y) and below(a,b) and sum(a)<sum(b)
                checks+=1
            if weight(x)==weight(y) and x!=y:
                assert not below(a,b) and not below(b,a)
                ties+=1
    print("proper inclusions, ordered same-weight distinctions",checks,ties)
    for x in ((0,0,0,0),(1,0,0,0),(2,0,0,0),(0,0,1,0),(0,0,2,0)):
        print("packet, weight, drops",x,weight(x),drops(x))
