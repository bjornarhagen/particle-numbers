"""284. Check using the exterior generator and homogeneous sine powers."""
import argparse
import csv
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, prod
from pathlib import Path


def table(file,names):
    with (Path(__file__).resolve().parent/file).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader)==names.split()
        return list(reader)


# y = sin²(theta/2)
VALUES = {"root":(-1,1,2,1), "gold":(-1,1,5,2),
          "silver":(0,1,2,2), "near":(8,0,0,13)}
SHIFTS = {}
for delta in (1,5,20,50):
    for j in (delta,-delta):
        tag = "r%+d"%j
        SHIFTS[tag] = j
        norm = (1500+j)**2-1250000
        assert norm>0
        VALUES[tag] = norm-1000*(1500+j),500000,5,norm


def signed(x,y,d):
    if y==0:
        return (x>0)-(x<0)
    assert d in (2,5)
    if y<0:
        return 1 if x>isqrt(d*y*y) else -1
    return 1 if x+isqrt(d*y*y)>=0 else -1


def enclose(v,width):
    a,b,d,q = v
    lo = isqrt(width*width*d)
    interval = [Fraction(a*width+b*i,q*width) for i in (lo,lo+1)]
    return min(interval),max(interval)


def order(v,w):
    a,b,d,q = v
    i,j,e,p = w
    if d==e or not b or not j:
        return signed(a*p-i*q,b*p-j*q,d if b else e)
    width = 1<<64
    while True:
        lower,upper = enclose(v,width)
        low,high = enclose(w,width)
        if upper<low:
            return -1
        if high<lower:
            return 1
        width *= width


def product(left,right,d):
    x,y = left
    a,b = right
    return a*x+b*y*d,a*y+b*x


def raised(v,k):
    a,b,d,q = v
    p,r = 1,0
    for i in range(k+1):
        if i%2:
            r += comb(k,i)*a**(k-i)*b**i*d**(i//2)
        elif i:
            p += comb(k,i)*a**(k-i)*b**i*d**(i//2)
        else:
            p = a**k
    return p,r,d,q**k


def transform(key,K,e):
    a,b,d,q = VALUES[key]
    y,z = (a,b),(q-a,-b)
    length = (K-e)//2
    weights = []
    for j in range(length+1):
        h = 1,0
        for i in range(length):
            h = product(h,y if i<j else z,d)
        weights.append(h)
    extra = y if e else (1,0)
    if K-e>2*length:
        extra = product(extra,z,d)
    return weights,extra,d,q**K


def columns(m,k):
    sets = sorted(combinations(range(m+1),k),key=lambda v:sum(1<<i for i in v))
    masks = [sum(1<<i for i in subset) for subset in sets]
    W = [prod(comb(m,i) for i in subset) for subset in sets]
    index = {s:i for i,s in enumerate(sets)}
    flip = [index[tuple(m-r for r in reversed(s))] for s in sets]
    K = k*(m+1-k)
    transitions = []
    for state in sets:
        edges = []
        for h in state:
            for neighbor,factor in ((h-1,-h),(h+1,m-h)):
                if factor and neighbor not in state:
                    target = tuple(sorted((set(state)-{h})|{neighbor}))
                    edges.append((index[target],factor))
        transitions.append(edges)
    for i,start in enumerate(sets):
        # Evolve all coefficients from a source row interpreted as a
        # column. Transposition changes only parity after normalization.
        last = [0]*len(sets)
        current = list(last)
        current[i] = 1
        history = [current]
        for r in range(K+1):
            next_row = [(K-r+1)*x for x in last]
            for value,edges in zip(current,transitions):
                if value:
                    for target,factor in edges:
                        next_row[target] += value*factor
            assert all(v%(r+1)==0 for v in next_row)
            last,current = current,[v//(r+1) for v in next_row]
            history.append(current)
        assert not any(current)
        for j in range(i,len(sets)):
            dual = tuple(sorted((flip[i],flip[j])))
            if dual<(i,j):
                continue
            copies = (1 if i==j else 2)*(1 if dual==(i,j) else 2)
            path = sum(abs(r-s) for r,s in zip(start,sets[j]))
            assert history[path][j] and not any(col[j] for col in history[:path])
            e = path%2
            assert not any(col[j] for col in history[1-e::2])
            poly = tuple(col[j] for col in history[e:K+1:2])
            yield masks[i],masks[j],copies,W[i],W[j],poly,e


def at_ideal(poly,e,K):
    # d/dy of each y^h (1-y)^(K-h) term after multiplying by y(1-y).
    # At the golden value 1-y=y², so reduce powers by y²=1-y.
    a,b = 0,0
    powers = [(1,0)]
    for _ in range(2*K+1):
        p,r = powers[-1]
        powers.append((r,p-r))
    for j,c in enumerate(poly):
        for l,t in enumerate(poly):
            h = j+l+e
            p,q = powers[2*K-h]
            r,s = powers[2*K-h+1]
            a += c*t*(h*p-K*r)
            b += c*t*(h*q-K*s)
    return signed(2*a-b,b,5)


def scan(m,k,totals):
    K = k*(m+1-k)
    transforms = [{key:transform(key,K,e) for key in VALUES} for e in (0,1)]
    smallest = {}
    multiplicity = 0
    for row,col,copies,u,v,P,e in columns(m,k):
        multiplicity += copies
        if m==8 and (row,col)==(106,113):
            # The transposed signed polynomial includes W_J/W_I.
            assert e==0 and 32*v==5*u
            assert P==(0,-5,55,-295,870,-1155,805,-280,35,0,0)
        active = []
        for key,(powers,factor,d,q) in transforms[e].items():
            a = sum(x*c for (x,y),c in zip(powers,P))
            b = sum(y*c for (x,y),c in zip(powers,P))
            s = signed(a,b,d)
            if key=="gold":
                sign_gold = s
            active.append((key,s))
            if s==0:
                totals[key][0] += copies
            # Source row above yields the transpose. Orthogonal
            # normalization therefore uses W(rows)/W(cols).
            x,y = product(product((a,b),(a,b),d),factor,d)
            x,t = divmod(x*u,v)
            y,h = divmod(y*u,v)
            assert not t and not h and signed(x,y,d)>=0
            relation = -1
            if key in smallest:
                (p,r,_,_),masks = smallest[key]
                relation = signed(x-p,y-r,d)
            if relation<=0:
                if relation<0:
                    masks = []
                    smallest[key] = (x,y,d,q),masks
                derivative = at_ideal(P,e,K) if key=="gold" else None
                masks.append((row,col,copies,derivative))
        assert sign_gold!=0
        for key,s in active:
            if s==-sign_gold:
                totals[key][1] += copies
    assert multiplicity==comb(m+1,k)**2
    for key,((a,b,d,q),masks) in smallest.items():
        assert signed(a*2**K-q,b*2**K,d)<=0
        g = gcd(a,b,q)
        yield key,(a//g,b//g,d,q//g),masks


def check(details):
    rows = table("minima.csv","m tilt zeros changes active down flat up rows columns a b d q")
    saved = {(int(m),key):tuple(map(int,rest)) for m,key,*rest in rows}
    controls = table("controls.csv","test value passed")
    expected = {test:(value,int(passed)) for test,value,passed in controls}
    assert len(saved)==len(rows) and len(expected)==len(controls)
    misses = []
    def test(name,value,ok=True):
        assert expected.pop(name)==(str(value),int(ok)),name
        if not ok:
            misses.append(name)

    prior = {6:(25,74,-103166195,46137325),
             7:(34,66,-212133486,94868979),
             8:(106,113,105772585776240,-47302938390320)}
    minima = {tag:{} for tag in VALUES}
    for m in range(6,11):
        peak = (m+1)//2
        K = peak*(m+1-peak)
        hits = {}
        totals = {tag:[0,0] for tag in VALUES}
        for k in range(1,peak+1):
            for tag,x,masks in scan(m,k,totals):
                data = minima[tag]
                delta = order(x,data[m]) if m in data else -1
                if delta==0:
                    hits[tag] += masks
                elif delta<0:
                    data[m] = x
                    hits[tag] = masks

        gold = minima["gold"][m]
        for tag,group in hits.items():
            val = minima[tag][m]
            assert order(val,(1,0,0,2**K))<=0
            nzeros,changes = totals[tag]
            if tag!="near":
                assert nzeros==0
            if tag in SHIFTS and changes>0:
                assert order(gold,(K*K*SHIFTS[tag]**2,0,0,4000**2))<=0
            n = sum(count for _,_,count,_ in group)
            slope = tuple(sum(count for _,_,count,s in group if s==h) for h in (-1,0,1))
            row,col = min((r,c) for r,c,_,_ in group)
            entry = nzeros,changes,n,*slope,row,col,*val
            assert saved.pop((m,tag))==entry,(m,tag,entry)
            if tag=="gold" and m<=8:
                r,c,p,t = prior[m]
                assert (r,c) in [(a,b) for a,b,_,_ in group]
                assert val==(p,t,5,1)
            if tag=="gold" and m==7:
                test("positive_7",slope[2],slope[0]+slope[1]==0)
            if tag=="gold" and m==8:
                test("zero_tail_8",2)

        def cmp(a,b="gold"):
            return order(minima[a][m],minima[b][m])
        if m<=8:
            old = ["root","near","gold","silver"] if m!=7 else ["near","gold","root","silver"]
            assert all(cmp(a,b)==1 for a,b in combinations(old,2))
            test(f"prior_{m}"," ".join(old))
        if m==7:
            for tag,key,direction in (("r+1","plus_7",1),("r-1","minus_7",-1)):
                test(key,cmp(tag),cmp(tag)==direction)
            better = sum(cmp(x,"near")==1 for x in SHIFTS)
            test("past_near_7",better,better!=0)
        if m>8:
            zeros = totals["near"][0]
            test(f"near_zeros_{m}",zeros,zeros==0)
            losses = (cmp("silver")==1)+(cmp("root")==1)
            test(f"losses_{m}",losses,losses!=0)
            test(f"near_win_{m}",cmp("near"),cmp("near")==1)
            wins = crosses = 0
            for tag in SHIFTS:
                if cmp(tag)==1:
                    wins += 1
                    crosses += int(totals[tag][1]!=0)
            test(f"wins_{m}",wins,wins!=0)
            test(f"crossings_{m}",crosses,crosses!=0)
        if details:
            print("284 m",m,"minima and crossings checked",flush=True)

    for method in ("raw","root"):
        worst = {}
        def exponent(m):
            return 1 if method=="raw" else (m+1)**2//4
        def score(x,m,y,n):
            return order(raised(minima[x][m],exponent(n)),raised(minima[y][n],exponent(m)))
        for tag in VALUES:
            worst[tag] = next(m for m in range(6,11)
                              if all(score(tag,m,tag,n)<=0 for n in range(6,11)))
            test(method+"_degree_"+tag,worst[tag])
        def better(x,y):
            return score(x,worst[x],y,worst[y])==1
        wins = sum(better(label,"gold") for label in SHIFTS)
        test(method+"_improvements",wins,wins!=0)
        for tag in VALUES:
            rank = 1+sum(better(other,tag) for other in VALUES)
            test(method+"_rank_"+tag,rank)
    assert not saved and not expected
    print("284 verified",len(rows),"minima and",len(controls),"controls, misses",misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    check(parser.parse_args().details)
