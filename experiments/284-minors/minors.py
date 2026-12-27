"""284. Expand signed integer determinants by their column prefixes."""
import csv
from itertools import combinations
from math import comb, factorial, gcd, prod


SHIFTS = (-50,-20,-5,-1,1,5,20,50)
# Positive x=(a+b sqrt(d))/q.
ANGLES = {"gold":(1,1,5,2), "silver":(1,1,2,1),
          "root":(0,1,2,2), "near":(8,0,0,5)}
ANGLES.update({f"r{r:+}":(500+r,500,5,1000) for r in SHIFTS})
PRIOR = {
    6:((25,74),(0,-15,120,-120,40,-5)),
    7:((34,66),(-6,57,-147,147,-57,6)),
    8:((106,113),(0,-32,352,-1888,5568,-7392,5152,-1792,224))
}


def sign(x):
    return (x>0)-(x<0)


def surd(u,v,d):
    if not v or not d:
        return sign(u)
    if u*v>=0:
        return sign(v)
    return sign(u)*sign(u*u-d*v*v)


def compare(a,b):
    x,y,d,g = a
    p,q,e,h = b
    u,v,w = x*h-p*g,y*h,-q*g
    if d==e:
        return surd(u,v+w,d)
    direction = surd(u,v,d)
    if not w:
        return direction
    if direction*w>=0:
        return sign(w)
    return direction*surd(u*u+d*v*v-e*w*w,2*u*v,d)


def power(x,k):
    a,b,d,q = x
    u,v = 1,0
    for _ in range(k):
        u,v = a*u+d*b*v,b*u+a*v
    return u,v,d,q**k


def rotation(m,k):
    n = m+1
    K,g = k*(n-k), k*(k-1)//2
    # Integer evaluation at a power of two packs the coefficients.
    # Original l1 norm <= k! 2^(mk). Dividing by (1+t^2)^g
    # increases this bound through degree K by at most
    # binom(g+floor(K/2),g) <= 2^(g+floor(K/2)).
    width = m*k+factorial(k).bit_length()+g+K//2+3
    T = 1<<width
    common = (1+T*T)**g
    matrix = {}
    for i in range(n):
        for j in range(n):
            matrix[i,j] = sum((-1)**(j-b)*comb(j,b)*comb(m-j,i-b)*T**(j+i-2*b)
                              for b in range(j+1) if 0<=i-b<=m-j)
    choices = {}
    subsets = {():0}
    flip = {}
    for r in range(1,k+1):
        choices[r] = []
        for I in combinations(range(n),r):
            mask = sum(1<<i for i in I)
            subsets[I] = mask
            flip[mask] = sum(1<<(m-i) for i in I)
            tail = [(i,subsets[I[:p]+I[p+1:]],(-1)**(r-1+p))
                    for p,i in enumerate(I)]
            choices[r].append((mask,tail))

    def prefix(J,first,old):
        r = len(J)+1
        for j in range(first,n-k+r):
            cols = J+(j,)
            b = subsets[cols]
            new = {}
            for a,pieces in choices[r]:
                if r==k:
                    orbit = {(a,b),(b,a),(flip[a],flip[b]),(flip[b],flip[a])}
                    if (a,b)!=min(orbit):
                        continue
                value = sum(s*old[h]*matrix[i,j] for i,h,s in pieces)
                if r<k:
                    new[a] = value
                    continue
                e = (sum(i for i,_,_ in pieces)+sum(cols))%2
                z,remain = divmod(value,common*(T if e else 1))
                assert not remain
                coefficients = []
                base = T*T
                for _ in range((K-e)//2+1):
                    # Only like-parity powers of t occur. The signed
                    # digits use a stricter bound than half the base.
                    c = (z+base//2)%base-base//2
                    assert abs(c)<T//2
                    coefficients.append(c)
                    z = (z-c)//base
                assert z==0 and any(coefficients)
                yield a,b,tuple(coefficients),e,len(orbit)
            if r<k:
                yield from prefix(cols,j+1,new)

    yield from prefix((),0,{0:1})


def evaluate(P,x):
    # q^(length-1) P(x)
    a,b,d,q = x
    u,v,w = P[-1],0,1
    for c in reversed(P[:-1]):
        w *= q
        u,v = a*u+b*d*v+w*c,a*v+b*u
    return u,v


def slope(P,e,K):
    # Multiply the logarithmic derivative by x(1+x)P.
    h = [0]*(len(P)+1)
    for j,c in enumerate(P):
        h[j] += (2*j+e)*c
        h[j+1] += (2*j+e-K)*c
    x = ANGLES["gold"]
    return surd(*evaluate(h,x),5)*surd(*evaluate(P,x),5)


def divide(value,base):
    a,b,w = value
    u,v,d,_ = base
    r,s,t = a*u-b*v*d,b*u-a*v,w*(u*u-d*v*v)
    assert t
    h = gcd(r,s,t)*sign(t)
    return r//h,s//h,d,t//h


def scan(m,k,counts):
    n = m+1
    K = k*(n-k)
    weights = {sum(1<<i for i in I):prod(comb(m,i) for i in I)
               for I in combinations(range(n),k)}
    local = {}
    total = 0
    for i,j,P,e,multiplicity in rotation(m,k):
        total += multiplicity
        if m in PRIOR and (i,j)==PRIOR[m][0]:
            # The degree-8 expression in the plan ends at x^8.
            # The determinant buffer goes through x^10 in this case.
            tail = (0,0) if m==8 else ()
            assert P==PRIOR[m][1]+tail
        for label,x in ANGLES.items():
            a,b,d,q = x
            u,v = evaluate(P,x)
            s = surd(u,v,d)
            if label=="gold":
                start = s
            counts[label][0] += multiplicity*(s==0)
            counts[label][1] += multiplicity*(start*s<0)

            # Common positive denominator (q+q*x)^K. Keep the
            # binomial ratio explicit during all comparisons.
            A,B = u*u+d*v*v,2*u*v
            if e:
                A,B = A*a+B*d*b,B*a+A*b
            f = weights[j]*(q if (K-e)%2 else 1)
            A,B,w = A*f,B*f,weights[i]
            order = -1
            if label in local:
                (p,r,t),winners = local[label]
                order = surd(A*t-p*w,B*t-r*w,d)
            if order<=0:
                if order<0:
                    winners = []
                    local[label] = (A,B,w),winners
                derivative = slope(P,e,K) if label=="gold" else None
                winners.append(((i,j),multiplicity,derivative))
    assert total==len(weights)**2
    for label,(value,hits) in local.items():
        a,b,d,q = ANGLES[label]
        result = divide(value,power((q+a,b,d,1),K))
        assert compare(result,(1,0,0,1<<K))<=0
        yield label,result,hits


def exponent(m):
    return (m+1)**2//4


def main():
    rows,tests = [],[]
    def record(name,value,good=True):
        tests.append((name,value,int(good)))

    results = {}
    shifts = [f"r{r:+}" for r in SHIFTS]
    for m in range(6,11):
        counts = {key:[0,0] for key in ANGLES}
        results[m] = minima = {}
        active = {}
        for k in range(1,(m+1)//2+1):
            for name,val,hits in scan(m,k,counts):
                order = compare(val,minima[name]) if name in minima else -1
                if order<0:
                    minima[name] = val
                    active[name] = hits
                elif order==0:
                    active[name].extend(hits)

        for name in ANGLES:
            hits = active[name]
            val = minima[name]
            zeros,changes = counts[name]
            assert name=="near" or not zeros
            assert compare(val,(1,0,0,1<<exponent(m)))<=0
            assert (compare(val,(0,0,0,1))==0)==bool(zeros)
            if changes and name in shifts:
                r = int(name[1:])
                cap = r*r*exponent(m)**2,0,0,16*10**6
                assert compare(minima["gold"],cap)<=0
            slopes = [sum(weight for _,weight,s in hits if s==t) for t in (-1,0,1)]
            size = sum(weight for _,weight,_ in hits)
            rows.append((m,name,zeros,changes,size,*slopes,*min(hits)[0],*val))
            if name=="gold" and m==7:
                record("positive_7",slopes[2],slopes[2]==size)

        def cmp(a,b="gold"):
            return compare(minima[a],minima[b])
        if m<=8:
            assert PRIOR[m][0] in [mask for mask,_,_ in active["gold"]]
            if m==8:
                record("zero_tail_8",2)
            order = ("near","gold","root","silver") if m==7 else ("root","near","gold","silver")
            assert all(cmp(a,b)>0 for a,b in zip(order,order[1:]))
            record(f"prior_{m}"," ".join(order))
        if m==7:
            record("plus_7",cmp("r+1"),cmp("r+1")>0)
            record("minus_7",cmp("r-1"),cmp("r-1")<0)
            wins = sum(cmp(s,"near")>0 for s in shifts)
            record("past_near_7",wins,wins>0)
        if m>=9:
            record(f"near_zeros_{m}",counts["near"][0],not counts["near"][0])
            losses = sum(cmp(s)>0 for s in ("silver","root"))
            record(f"losses_{m}",losses,losses>0)
            record(f"near_win_{m}",cmp("near"),cmp("near")>0)
            winners = [s for s in shifts if cmp(s)>0]
            crossings = sum(counts[s][1]>0 for s in winners)
            record(f"wins_{m}",len(winners),bool(winners))
            record(f"crossings_{m}",crossings,crossings>0)
        print("284 degree",m,"scored",flush=True)

    for label,scale in (("raw",lambda m:1),("root",exponent)):
        worst = {}
        for key in ANGLES:
            i = 6
            for j in range(7,11):
                if compare(power(results[j][key],scale(i)),
                           power(results[i][key],scale(j)))<0:
                    i = j
            worst[key] = i
            record(f"{label}_degree_{key}",i)

        def beats(a,b):
            i,j = worst[a],worst[b]
            return compare(power(results[i][a],scale(j)),power(results[j][b],scale(i)))>0
        for key in ANGLES:
            record(f"{label}_rank_{key}",1+sum(beats(other,key) for other in ANGLES))
        winners = sum(beats(key,"gold") for key in shifts)
        record(label+"_improvements",winners,winners>0)

    for table,names,data in (
        ("minima","m tilt zeros changes active down flat up rows columns a b d q",rows),
        ("controls","test value passed",tests)):
        with open(table+".csv","w",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow(names.split())
            writer.writerows(data)
    print("284 misses",[key for key,_,ok in tests if not ok])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
