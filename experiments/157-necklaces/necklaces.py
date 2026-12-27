"""A weighted-necklace family of persistent histogram ambiguities."""
from collections import Counter
import csv
from fractions import Fraction
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def bracket(f):
    lo,hi = Fraction(0),Fraction(1)
    for _ in range(50):
        mid = (lo+hi)/2
        if f(mid)>0:
            lo = mid
        else:
            hi = mid
    assert f(lo)>0 and f(hi)<0
    return lo,hi


def roots():
    for a,b,c in ((1,2,3),(3,4,5),(1,3,4),(2,3,5)):
        d = b+c-a
        t,u = bracket(lambda x:1-x**b-x**c)
        r,s = bracket(lambda x:1-x**(b-a)-x**b+x**d)
        # f=(1-x^(b-a))*(1-x^b-x^c)+x^c-x^(2b-a).
        left = Counter({0:1,b-a:-1,b:-1,d:1})
        right = Counter({c:1,2*b-a:-1}) if c!=2*b-a else Counter()
        for j,sign in ((0,1),(b-a,-1)):
            right[j] += sign
            right[j+b] -= sign
            right[j+c] -= sign
        assert left==right
        if c==2*b-a:
            assert (r,s)==(t,u)
        elif c<2*b-a:
            assert u<r
        else:
            assert s<t
        if a==1 and b==2:
            answer = r,s
    return answer


def rotate(word):
    return min(word[j:]+word[:j] for j in range(len(word)))


def words(n,prefix=""):
    if n==0:
        if rotate(prefix)==prefix:
            yield prefix
    for x in (0,1):
        if n>=3-x:
            yield from words(n-3+x,prefix+str(x))


def ring(labels):
    bits = []
    levels = {}
    for x,y in zip(labels,labels[1:]+labels[0]):
        levels[len(bits)] = x
        gap = 3+int(x)-2*int(y)
        bits.extend([1]+[0]*(gap-1))
    return tuple(bits),levels


def pair(labels):
    x,u = ring(labels)
    y,v = ring(labels[::-1])
    n = len(x)
    assert n==len(y) and rotate(x) not in (rotate(y),rotate(y[::-1]))
    def lags(tags):
        return Counter(((i-j)%n,a,b) for i,a in tags.items() for j,b in tags.items())
    assert lags(u)==lags(v)
    return x,y


def powers(n):
    # Pack powers in the integral basis 1,beta,beta^2 for comparisons.
    scale = 1<<112
    a,b,c = 1,0,0
    size = 0
    p = []
    for _ in range(max(16,2*n)):
        p.append(a+scale*(b+scale*c))
        size += abs(a)+abs(b)+abs(c)
        a,b,c = c,a,b-c
    # Each register uses a subset of powers. For the mixed moment
    # each of two rings contributes at most 7*7*2 terms per site.
    assert 400*n*size<scale
    return p


def full(x,y,p):
    n = len(x)
    arrays = [[0]*n,[0]*n]
    for j in range(2*n):
        for u,mask in zip(arrays,(x,y),strict=True):
            for i,bit in enumerate(mask):
                if bit:
                    u[(i+j)%n] += p[j]
        assert sorted(arrays[0])==sorted(arrays[1])


def count():
    lo,hi = roots()
    S = [3,0,2]
    R = [0]
    phi = [sum(gcd(i,d)==1 for i in range(d)) for d in range(201)]
    for n in range(1,201):
        if n>2:
            S.append(S[n-2]+S[n-3])
        R.append(int(2<=n<=6)+sum(R[n-j] for j in (4,6) if j<=n))
        numerator = sum(phi[d]*S[n//d] for d in range(1,n+1) if n%d==0)
        necklaces,rem = divmod(numerator,n)
        assert rem==0
        pairs,rem = divmod(necklaces-R[n],2)
        assert rem==0 and pairs>=0
        if n<=30:
            names = set(words(n))
            assert len(names)==necklaces
            symmetry = 0
            seen = set()
            p = powers(n)
            for word in names:
                rev = rotate(word[::-1])
                assert rev in names
                symmetry += word==rev
                if word<rev:
                    x,y = pair(word)
                    keys = rotate(x),rotate(y)
                    assert not seen.intersection(keys)
                    seen.update(keys)
                    full(x,y,p)
            assert symmetry==R[n] and len(seen)==2*pairs
        if n>3 and phi[n]==n-1:
            assert necklaces*n==S[n]
        if n>=100:
            assert 999<2000*n*pairs*lo**n<2000*n*pairs*hi**n<1001
        yield n,S[n],necklaces,R[n],pairs


def spread():
    return "".join("0"*k+"1" for k in (9,10,11,13))


def canonical(u,v):
    return "0"*(u-1)+"1"*(v-1)+"01"


def probe(labels,name):
    x,y = pair(labels)
    n = len(x)
    p = powers(n)
    full(x,y,p)
    def first(key):
        for t in range(1,8):
            def hist(z):
                return Counter(key(z,i,t) for i in range(n))
            if hist(x)!=hist(y):
                return t
        return 0
    binary = first(lambda z,i,t:tuple(z[i-j] for j in range(t)))
    half = first(lambda z,i,t:sum(z[i-j]<<(t-1-j) for j in range(t)))
    rev = first(lambda z,i,t:sum(p[j]*z[(i+j)%n] for j in range(t)))
    def moment(z):
        return sum(p[a+b+c] for i in range(n) for a in range(7) if z[i-a]
                   for b in range(7) if z[i-b] for c in range(2) if z[i-c])
    delta = moment(x)-moment(y)
    assert delta in (0,-2*p[7])
    return n,labels.count("0"),labels.count("1"),name,binary,half,rev,delta//p[7]


def probes():
    for n in [15,*range(17,65)]:
        u = 3 if n%2 else 4
        yield probe(canonical(u,(n-3*u)//2),"run")
    yield probe(canonical(43,4),"run")
    yield probe(spread(),"spread")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("counts","n perrin necklaces symmetric pairs",count())
    save("probes","n u v layout binary half reverse mixed",probes())
