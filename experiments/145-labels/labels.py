"""Test single and paired readings at the exceptional roots of 140."""
from collections import Counter
import csv
from itertools import combinations
from pathlib import Path


HERE = Path(__file__).resolve().parent


def save(file,fields,rows):
    with (HERE/(file+".csv")).open("w",newline="") as stream:
        data = csv.writer(stream,lineterminator="\n")
        data.writerow(fields.split())
        data.writerows(rows)


def inputs(a,b,c):
    m = b+c
    return (({0,c,m+c},{c+a,m+c+a,2*m+a}),
            ({0,m,m+c},{a,m+c+a,2*m+a}))


def distances(n,x,y):
    return Counter((u-v)%n for u in x for v in y)


def labels(n,U,V,a,b,c):
    # Exponents of the steady register relative to the type-A value.
    v = []
    for j in range(n):
        if j in U:
            v.append(0)
        elif j in V:
            v.append(a-b)
        else:
            v.append(v[-1]+1)
    for i,q in enumerate(v):
        if i in U:
            assert v[i-1]==c-1
        elif i in V:
            assert v[i-1]==a-1
        for k in range(a-b,c):
            diff = (q==k)-(v[i-1]==k-1)
            assert diff==(i in U)*((k==0)-(k==c))+(i in V)*((k==a-b)-(k==a))
    return v


def histories(a,b,c):
    n = 3*(b+c)
    X,Y = inputs(a,b,c)
    for i in (0,1):
        for j in (0,1):
            assert distances(n,X[i],X[j])==distances(n,Y[i],Y[j])
    u,v = [labels(n,*ring,a,b,c) for ring in (X,Y)]
    for t in range(1,2*n+2):
        counts,other = [Counter((row[i],row[i-t%n]) for i in range(n)) for row in (u,v)]
        assert counts==other
        yield a,b,c,n,t,len(counts),max(counts.values())


def word_table(bits,n,s):
    return Counter(tuple(int((i-k)%n in bits) for k in range(s)) for i in range(n))


def remainder(p,a,b,c):
    # Reduce by 1-r^(b-a)-r^b+r^(b+c-a) in increasing powers.
    out = list(p)
    d = b+c-a
    while len(out)>d:
        v = out.pop()
        off = len(out)-d
        out[off] -= v
        out[off+b-a] += v
        out[off+b] += v
    return tuple(out+[0]*(d-len(out)))


def mixed(words,t):
    out = Counter()
    for word,weight in words.items():
        if weight:
            taps = [i for i,x in enumerate(word) if x]
            for x in taps:
                for y in taps:
                    for z in taps:
                        if z<t:
                            out[x+y+z] += weight
    return out


def paired(a,b,c):
    m,n,s = b+c,3*(b+c),a+b+c+1
    X,Y = [U|V for U,V in inputs(a,b,c)]
    assert word_table(X,n,s-1)==word_table(Y,n,s-1)
    words = word_table(X,n,s)
    words.subtract(word_table(Y,n,s))
    expected = Counter()
    for r in (0,1):
        for q in (0,1):
            for interior,sign in (({a,m},1),({b,a+b},-1)):
                word = (r,*(int(i in interior) for i in range(1,s-1)),q)
                expected[word] = sign*(1 if r==q else -1)
    assert words==expected
    for t in range(1,s):
        observed = mixed(words,t)
        polynomial = [0]*(3*s)
        for j,v in observed.items():
            polynomial[j] += v
        for j,v in ((a,1),(m,1),(b,-1),(a+b,-1)):
            if j<t:
                polynomial[s-1+j] -= 2*v
        assert not any(remainder(polynomial,a,b,c))
        sign = int(a<t<=a+b)-int(a+b<t<=m)
        if not sign:
            counts = Counter()
            for w,d in words.items():
                counts[remainder(w,a,b,c),remainder(w[:t],a,b,c)] += d
            assert not any(counts.values())
        coeff = " ".join(f"{i}:{v}" for i,v in sorted(observed.items()) if v)
        yield a,b,c,n,s,t,sign,coeff


def controls(name,a,b,c,n,X,Y):
    # At 1/2, clear the common denominator at each width separately.
    left,right = [0]*n,[0]*n
    first,third = 0,0
    same_square = 1
    for t in range(1,n+1):
        for bits,row in ((X,left),(Y,right)):
            row[:] = [(row[i-1]+((i in bits)<<(t-1))) for i in range(n)]
        if not first and Counter(left)!=Counter(right):
            first = t
        if not third and sum(x**3 for x in left)!=sum(x**3 for x in right):
            third = t
        assert sum(left)==sum(right)
        if sum(x*x for x in left)!=sum(x*x for x in right):
            same_square = 0
    # Pair equality implies equal second moments for every retention.
    assert distances(n,X,X)==distances(n,Y,Y) and same_square
    structural = name=="triple"
    if structural:
        for u in range(n):
            for v in range(n):
                def count(bits):
                    return sum((i+u)%n in bits and (i+v)%n in bits for i in bits)
                assert count(X)==count(Y)
    return name,a,b,c,n,first,third,same_square,int(structural)


def run():
    history,delays,checks = [],[],[]
    cases = [(a,b,c) for a,b,c in combinations(range(1,10),3) if b+c<=10]
    assert len(cases)==20
    for a,b,c in [*cases,(6,8,10),(1,2,55)]:
        history.extend(histories(a,b,c))
        delays.extend(paired(a,b,c))
        X,Y = [U|V for U,V in inputs(a,b,c)]
        checks.append(controls("blind",a,b,c,3*(b+c),X,Y))
    for d in (1,2):
        checks.append(controls("triple","","","",12*d,
                               {0,d,3*d,4*d,5*d,8*d},{0,3*d,4*d,5*d,7*d,8*d}))
    save("histories","a b c n t pairs largest",history)
    save("delays","a b c n s t sign raw",delays)
    save("controls","case a b c n first_hist_half first_cube_half same_square same_triples",checks)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
