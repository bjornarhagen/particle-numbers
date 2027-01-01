"""Freeze a reader, then change one entire ordered product without consulting it."""
from itertools import product
from collections import Counter
from blind_tables import table, mixing
from table_changes import same
from drop_associativity import readings


def alternatives(z,words):
    for j in range(4):
        for row in words:
            if z[j]!=row:
                yield z[:j]+(row,)+z[j+1:]


def distance(x,y):
    return sum(abs(i-j) for a,b in zip(x,y) for i,j in zip(a,b))


if __name__=="__main__":
    for cap in (1,2):
        words=list(product(range(cap+1),repeat=3))
        passed={z for z,ok in readings(cap) if ok}
        count=Counter()
        by_distance=Counter()
        retained=Counter()
        for z in sorted(passed):
            hits=0
            for w in alternatives(z,words):
                count["trials"]+=1
                one=distance(z,w)==1
                count["one step"]+=one
                mixed=mixing(table(w))
                count["still mixing"]+=mixed
                if same(z,w):
                    hits+=1
                    by_distance[distance(z,w)]+=1
                    assert not one
                    if mixed:
                        assert w in passed
                        count["same among mixed"]+=1
                elif w in passed:
                    count["new reading"]+=1
            retained[hits]+=1
        print("cap",cap,"trials and controls",sorted(count.items()))
        print("all hits and active starting laws",sum(by_distance.values()),len(passed)-retained[0])
        print("hits by distance",sorted(by_distance.items()))
