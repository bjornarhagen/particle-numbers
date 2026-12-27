"""Recover six-mark rings by consecutive gaps. Run python run.py 126."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal as D, localcontext
from itertools import accumulate, combinations, pairwise, permutations
from pathlib import Path


HERE = Path(__file__).resolve().parent
CLASSES = "row X Y mirror left right copies"
SIZES = ("n test X Y last orbits ties half past nonmirror lag_nonmirror "
         "triple cube folded raw_retention attenuation retention ns gap scaled")
SMALL = range(12,31)
LARGE = (31,37,41,53,61,97,137,271,1000)
TUNE = (15,21,27,33,63,123,243,483,963)
EXAMPLES = [
    ("000101","001001"), ("000102","001002"), ("000102","000201"),
    ("001012","001201"), ("001021","002101"), ("001102","002011"),
    ("001023","002301"), ("010212","012021"), ("010213","013021"),
    ("010203","010302"), ("001101","001011"),
]


def pack(values):
    return " ".join(map(str,values))


def cyclic(x):
    return min(x[i:]+x[:i] for i in range(len(x)))


def partitions(n,maximum=6):
    if n==0:
        yield ()
    for t in range(min(maximum,n),0,-1):
        for rest in partitions(n-t,t):
            yield t,*rest


def runs(word,k):
    return Counter((word+word)[i:i+k] for i in range(6))


def class_key(x,y):
    # Normalize simultaneous changes of alphabet, either order and both rotations.
    letters = sorted(set(x))
    images = []
    for mapping in permutations(letters):
        if any(x.count(a)!=x.count(b) for a,b in zip(letters,mapping)):
            continue
        tr = str.maketrans("".join(letters),"".join(mapping))
        images.append(tuple(sorted((cyclic(x.translate(tr)),cyclic(y.translate(tr))))))
    return min(images)


def classes():
    copies = Counter()
    for sizes in partitions(6):
        symbols = "".join(str(i)*s for i,s in enumerate(sizes))
        groups = defaultdict(set)
        for p in permutations(symbols):
            x = cyclic("".join(p))
            groups[tuple(sorted(runs(x,2).elements()))].add(x)
        for words in groups.values():
            for x,y in combinations(words,2):
                copies[class_key(x,y)] += 1
    assert len(copies)==len(EXAMPLES)
    for i,(x,y) in enumerate(EXAMPLES,1):
        assert runs(x,2)==runs(y,2) and cyclic(x)!=cyclic(y)
        k = next(t for t in range(3,7) if runs(x,t)!=runs(y,t))
        a,b = runs(x,k),runs(y,k)
        yield (i,x,y,int(cyclic(x)==cyclic(y[::-1])),pack(sorted((a-b).elements())),
               pack(sorted((b-a).elements())),copies.pop(class_key(x,y)))
    assert not copies


def inventory(n):
    for cuts in combinations(range(1,n),5):
        x = tuple(b-a for a,b in pairwise((0,)+cuts+(n,)))
        if x==cyclic(x):
            yield x


def profile(x):
    # Encode each exact endpoint-to-endpoint word with its first mark at the high bit.
    codes = []
    for i in range(6):
        word = 1
        for gap in (x+x)[i:i+5]:
            word = (word<<gap)+1
            codes.append(word)
    return tuple(sorted(codes))


def last(a,b):
    return next(min(i,j).bit_length()-1 for i,j in zip(a,b) if i!=j)


def maximum(n):
    return 2*n//3-2+int(n%6==3)


def long_pairs(n):
    # Exactly the pairs predicted from the two surviving symbolic rows.
    out = {}
    def include(x,h):
        pair = tuple(sorted((cyclic(x),cyclic(x[::-1]))))
        if 2*h>n:
            assert pair not in out and pair[0]!=pair[1]
            out[pair] = h
    for a in range(1,n//3+1):
        if n%3==0:
            b = n//3-a
            if b>a:
                include((a,a,b,b,a,b),3*a+b)
        for b,c in combinations(range(1,n-3*a),2):
            d = n-3*a-b-c
            if d>c and a not in (b,c,d):
                include((a,b,a,c,a,d),a+b+c)
    return out


def geometry(n):
    words = sorted((profile(x),x) for x in inventory(n))
    ties,half = Counter(),Counter()
    past = {}
    top = 0
    nonmirror = matched = None
    # Equal short runs form contiguous groups in this order. If such a group
    # contains any nonmirrors, at least one adjacent pair in it is nonmirror.
    for (a,x),(b,y) in pairwise(words):
        k = last(a,b)
        top = max(k,top)
        if y!=cyclic(x[::-1]):
            nonmirror = max(k,nonmirror or 0)
            assert k<n//2
        if 2*k>n:
            past[tuple(sorted((x,y)))] = k
    assert top==maximum(n) and past==long_pairs(n)
    for p,x in words:
        ties[tuple(z for z in p if z<1<<top)] += 1
        half[tuple(z for z in p if z<1<<(n//2))] += 1
    by_lag = sorted((tuple(z.bit_length() for z in p),p,x) for p,x in words)
    for (s,a,x),(t,b,y) in pairwise(by_lag):
        if s==t and y!=cyclic(x[::-1]):
            matched = max(last(a,b),matched or 0)
    def number(counter):
        return sum(z*(z-1)//2 for z in counter.values())
    if n%3==0:
        assert matched==nonmirror==n//2-1
    if n==27:
        assert number(ties)==1
    return dict(n=n,test="all",last=top,orbits=len(words),ties=number(ties),
                half=number(half),past=len(past),nonmirror=nonmirror,lag_nonmirror=matched)


def constructions(n):
    q,j = divmod(n,3)
    b,c,d = ((q-2,q-1,q),(q-2,q-1,q+1),(q-2,q,q+1))[j]
    yield "row10",(1,b,1,c,1,d),(1,b,1,d,1,c),1+b+c
    if j:
        return
    a = (q-1)//2
    b = q-a
    yield "row11",(a,a,b,b,a,b),(a,a,b,a,b,b),3*a+b
    z = n//6
    if n%6==0:
        a,b,c = z-1,z+1,z
        yield "row8",(a,b,a,c,b,c),(a,b,c,a,c,b),3*z-1
    else:
        a,b,c,d = z,z+1,z-1,z+2
        yield "row9",(a,b,a,c,b,d),(a,b,d,a,c,b),3*z
    if n==27:
        yield "other",(3,4,6,5,4,5),(3,4,5,4,6,5),12


def probe(n,name,x,y,w):
    a,b = profile(x),profile(y)
    assert last(a,b)==w and sum(x)==sum(y)==n
    assert list(map(int.bit_length,a))==list(map(int.bit_length,b))
    assert (cyclic(x)==cyclic(y[::-1]))==(name in ("row10","row11"))
    X,Y = ({0,*accumulate(g[:-1])} for g in (x,y))
    def counts(m):
        return Counter((p-i)%n for i in m if (i+w)%n in m
                       for p in m if 0<(p-i)%n<w)
    triple = counts(X)
    triple.subtract(counts(Y))
    def cube(m):
        bits = sum(1<<i for i in m)
        ring = bits+(bits<<n)
        # At r=1/2 this scales each memory by 2^w.
        return sum(((ring>>j)%(1<<(w+1)))**3 for j in range(n))
    direct = cube(X)-cube(Y)
    reflected = cube({(-i)%n for i in X})-cube({(-i)%n for i in Y})
    complement = cube(set(range(n))-X)-cube(set(range(n))-Y)
    assert direct==-complement==6*sum(c*(1<<(w+j)) for j,c in triple.items())
    if name in ("row10","row11"):
        assert direct and reflected==-direct
    return dict(n=n,test=name,X=pack(x),Y=pack(y),last=w,
                triple=pack(f"{j}:{c}" for j,c in sorted(triple.items()) if c),
                cube=direct,folded=direct+reflected)


def optimize(n):
    m = 2*n//3
    with localcontext() as ctx:
        ctx.prec = 60
        a,b = D(0),D(1)
        for _ in range(170):
            r = (a+b)/2
            if 2*(1-r**m)*(1+r)<n*(1-r)*(1+r**m):
                a = r
            else:
                b = r
        def raw(x):
            return 6*x**(n-2)*(1-x)
        def normalized(x):
            return raw(x)*(1-x)**3/(n*(1-x**m)**3)
        x = D(n-2)/(n-1)
        assert raw(x)>raw(r) and normalized(r)>normalized(x)
        values = x,x**(n-2),r,-n*r.ln(),normalized(r),normalized(r)*n**5
        return dict(n=n,test="tune",**dict(zip(
            "raw_retention attenuation retention ns gap scaled".split(),
            (format(v,".20g") for v in values),strict=True)))


def main():
    with (HERE/"classes.csv").open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(CLASSES.split())
        writer.writerows(classes())
    with (HERE/"sizes.csv").open("w",newline="") as stream:
        writer = csv.DictWriter(stream,SIZES.split(),lineterminator="\n")
        writer.writeheader()
        for n in SMALL:
            writer.writerow(geometry(n))
        for n in (*SMALL,*LARGE):
            for entry in constructions(n):
                writer.writerow(probe(n,*entry))
        for n in TUNE:
            writer.writerow(optimize(n))
    print("126  Checked symbolic orders, 19 whole sizes, extremal pairs and retention optima.")


if __name__=="__main__":
    main()
