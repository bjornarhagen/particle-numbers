"""All ordered binary collision tables with one supplied unit, three species."""
from itertools import product
from collections import Counter


def basis(n):
    return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))


def table(words):
    e=basis(3)
    a,b,c,d=words
    return (e,(e[1],a,b),(e[2],c,d))


def mixing(T):
    # Strict one-step reachability in each argument, with all possible partners.
    return all(any(T[i][j][k] for j in range(3)) and any(T[j][i][k] for j in range(3))
               for i in (1,2) for k in range(3))


def associative(T):
    for i,j,k in product((1,2),repeat=3):
        a,b,c=T[i][j]
        d,e,f=T[j][k]
        for t in range(3):
            if a*int(k==t)+b*T[1][k][t]+c*T[2][k][t]!=d*int(i==t)+e*T[i][1][t]+f*T[i][2][t]:
                return False
    return True


def law_list(maximum=1):
    words=list(product(range(maximum+1),repeat=3))
    for z in product(words,repeat=4):
        T=table(z)
        if mixing(T) and associative(T):
            yield z


if __name__=="__main__":
    count=Counter()
    kept=[]
    for z in product(list(product((0,1),repeat=3)),repeat=4):
        T=table(z)
        a,m=associative(T),mixing(T)
        count[a,m]+=1
        if a and m:
            kept.append(z)
    print("associative, mixing, count")
    for key,n in sorted(count.items()):
        print(*key,n)
    print("kept, commutative, one output per pair",len(kept),sum(b==c for a,b,c,d in kept),
          sum(all(sum(v)==1 for v in z) for z in kept))
    assert sum(count.values())==4096
