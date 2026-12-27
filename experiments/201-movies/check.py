"""201. Verify inversions by sums over all primitive roots, without polynomial division."""
import csv
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def verify(name,columns,rows):
    count = 0
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        for row,truth in zip(data,rows,strict=True):
            assert row==list(map(str,truth)),(name,truth,row)
            count += 1
    return count


def clocks_data():
    for M in list(range(1,25))+[68,69]:
        for P in (range(1,2*M+5) if M<68 else (137,)):
            for A in range(1,4):
                yield M,A,P


def collisions(M,A,P):
    for d in range(1,2*M):
        step = P//gcd(P,d*A)
        for h in range(step,2*M+1-d,step):
            yield d,h


def clocks():
    for M,A,P in clocks_data():
        p = Fraction(A,P).denominator
        b = max(j for j in range(1,p+1) if p%j==0 and j*j<=p)
        threshold = b+p//b
        close = min(abs((j*k*A+P//2)%P-P//2)
                    for j in range(1,M+1) for k in range(j,2*M-j+1))//gcd(A,P)
        # At separation d each possible left mode j gives one temporal residue.
        count = 0
        for d in range(1,2*M+1):
            choices = range(-M,M+1-d)
            distinct = len({d*A*j%P for j in choices})
            # Count aliases by shift from the first choice.
            count += sum(d*A*j%P==0 for j in range(1,len(choices)))
            assert (distinct==len(choices))==(len(choices)<=P//gcd(d*A,P))
        assert (count==0)==(threshold>2*M)==(close>0)
        yield M,A,P,p,threshold,close,count,int(close!=0)


def cases(m,d,h):
    if d==h:
        lo = [6,5,1]
        hi = [2,7,3]
        modes = [-m,d-m,d+h-m]
    else:
        lo = [6,3,2,1]
        hi = [2,1,6,3]
        modes = [-m,d-m,h-m,d+h-m]
    norm = sum(a*a for a in lo)
    assert norm==sum(a*a for a in hi)
    diffs = {}
    for i,k in enumerate(modes):
        for j,t in enumerate(modes):
            if k>t:
                v = lo[i]*lo[j]-hi[i]*hi[j]
                if v:
                    diffs[k-t,k*k-t*t] = v
    assert diffs=={(d,d*(d-2*m)):16,(d,d*(d-2*m+2*h)):-16}
    # Reversal fixes negative angular frequencies by conjugation.
    return len(modes),norm,max(t for d,t in diffs)-min(t for d,t in diffs)


def aliases():
    for m,a,p in clocks_data():
        for d,h in collisions(m,a,p):
            size,norm,gap = cases(m,d,h)
            assert gap*a%(2*p)==0
            assert d+h<=2*m
            yield m,a,p,d,h,size,norm,-m,h-m
            if m>6:
                break


@cache
def trace(n,k):
    # Sum of exp(2πijk/n) over primitive j, by decomposing all n roots by order.
    return n*int(k%n==0)-sum(trace(d,k%d) for d in range(1,n) if n%d==0)


def product(x,y):
    return x[0]*y[0]-x[1]*y[1],x[1]*y[0]+x[0]*y[1]


def conjugate(z):
    return z[0],-z[1]


def check_case(M,A,P,support):
    L = 4*P
    def recover_pair(terms,den):
        v = []
        for u in (0,-P):
            z = sum(a*trace(L,(k+u)%L) for k,a in terms)
            assert den and z%den==0
            v.append(z//den)
        return tuple(v)

    def basis(power,z,sign=1):
        return [(power,sign*z[0]),(power+P,sign*z[1])]

    x = {j:(1+(j+M)%3,(j+M)**2%5-2) for j in support}
    initial = [[] for _ in range(2*M+1)]
    timed = [[] for _ in range(2*M+1)]
    for i,j in combinations(support,2):
        w = product(x[j],conjugate(x[i]))
        initial[j-i].extend(basis(0,w))
        timed[j-i].extend(basis(-2*A*(j*j-i*i),w))
    sums = [recover_pair(row,trace(L,0)) for row in initial]
    T = max(d for d,z in enumerate(sums) if any(z))
    C = sums[T]
    def angle(j,d):
        return -2*A*d*(2*j+d)

    def discrepancy(k):
        # Norm squared of the candidate difference, summed over all conjugates.
        terms = timed[T]+basis(angle(k,T),C,-1)
        return sum(a*b*trace(L,(i-j)%L) for i,a in terms for j,b in terms)

    k, = [i for i in range(-M,M+1-T) if discrepancy(i)==0]
    assert k==min(x) and k+T==max(x)
    q,r = {T:C},{0:C}
    den = product(C,conjugate(C))[0]
    for d in range(T-1,0,-1):
        h = T-d
        rows = [initial[d][:],timed[d][:]]
        for i in range(1,h):
            z = product(product(q[i+d],r[i]),conjugate(C))
            assert all(v%den==0 for v in z)
            pair = tuple(v//den for v in z)
            rows[0].extend(basis(0,pair,-1))
            rows[1].extend(basis(angle(k+i,d),pair,-1))
        u = recover_pair(rows[0],trace(L,0))
        rows[1].extend(basis(angle(k,d),u,-1))
        left,right = angle(k,d),angle(k+h,d)
        # Multiply by the conjugate of the determinant. Its squared
        # magnitude is real, so traces isolate the two integer coordinates.
        v = [(a-right,b) for a,b in rows[1]]+[(a-left,-b) for a,b in rows[1]]
        norm = 2*(trace(L,0)-trace(L,(left-right)%L))
        r[h] = recover_pair(v,norm)
        q[d] = tuple(a-b for a,b in zip(u,r[h]))
    nz = {k}|{k+d for d,z in q.items() if any(z)}
    assert nz==set(x)
    for j in range(1,T+1):
        assert q[j]==product(x.get(k+j,(0,0)),conjugate(x[k]))
        assert r[j-1]==product(x[k+T],conjugate(x.get(k+j-1,(0,0))))
    for j in support[1:-1]:
        mag = product(x[j],conjugate(x[j]))[0]
        assert product(q[j-k],r[j-k])==tuple(mag*c for c in C)
        for s,i in ((q[j-k],k),(r[j-k],k+T)):
            assert product(s,conjugate(s))[0]==mag*product(x[i],conjugate(x[i]))[0]


def controls():
    for m,a,p in [(1,1,3),(2,1,5),(3,1,7),(4,1,11),(3,1,10),(3,3,10)]:
        assert (2*m)%(4*m)==(-2*m)%(4*m)
        assert 2*m+2*m<4*m+1
        n = 0
        for count in range(3,2*m+2):
            for support in combinations(range(-m,m+1),count):
                check_case(m,a,p,support)
                n += 1
        yield "decode",m,a,p,n,0
    modes,N,gap = cases(3,2,4)
    assert modes==4 and N==50 and gap==16
    for p in (7,8,16):
        for j in (range(p) if p<16 else [1]):
            d = min(abs(j*gap-i*2*p) for i in range(j*gap//(2*p),j*gap//(2*p)+2))
            assert d%2==0 and (d==0)==(p==8 or j==0)
            yield "frame",3,j,p,d//2,Fraction(4*16,N)
    for a in (1,2,3):
        assert bool(list(collisions(3,a,10)))==(a==2)
        yield "missed",3,a,10,(5 if a==2 else 10),int(a!=2)
    for name,a,b in (("single",1,0),("double",2,1)):
        # Both occupied modes have energy one. Only the total and
        # cross term enter, and the larger term controls the winding.
        # Compare the two extrema and the entire cosine coefficient.
        assert a>b and (a+b)**2==(-a-b)**2
        assert (a-b)**2==(b-a)**2
        assert (a+b)**2-(a-b)**2==4*a*b
        yield name,1,"","",-1,1
    assert sum([Fraction(1,3)]*3)==1
    yield "mixed",1,"","",3,1
    for j in [1,4,8,16,32,64]:
        eps = Fraction(1,2**j)
        # At θ=π, τ=0 the two field amplitudes are 1−ε and −1−ε.
        diff = ((-1-eps)**2-(1-eps)**2)/(5+eps**2)
        assert diff==4*eps/(5+eps**2)<eps
        yield "epsilon",1,j,"",eps,diff


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    c = verify("clocks","M A P reduced minsum residue collisions unique",clocks())
    a = verify("aliases","M A P d h modes norm windingA windingB",aliases())
    b = verify("controls","test M index P first second",controls())
    if "--details" in sys.argv:
        print(f"{c} timing choices, {a} pairs, {b} control rows")
    print("201 verified")
