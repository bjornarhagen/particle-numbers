"""Three interval inputs. Exact mass, centroid, and finite receiver readings."""
from fractions import Fraction as F
from itertools import product


def flows(a,b):
    return (a*a,a*b,b),(a,a*b,b*b)


def cdf(r,weights,boxes):
    total=F(0)
    for idx in product((0,1),repeat=3):
        excess=r-sum(w*row[i] for w,row,i in zip(weights,boxes,idx))
        total+=(-1)**sum(idx)*max(excess,0)**3
    for w,(lo,hi,m) in zip(weights,boxes):
        total*=m/(w*(hi-lo))
    return total/6


def interval(center,mass,width=F(3,4)):
    return (center-width/2,center+width/2,F(mass))


def main():
    boxes=[interval(c,m) for c,m in [(0,2),(2,3),(4,1)]]
    for v,w,r in [(1,1,1),(1,1,2),(1,2,2),(3,1,1)]:
        a,b=F(r*w,v+w),F(r*v,v+w)
        print("speeds, label scale",v,w,r)
        for ws in flows(a,b):
            x=sum(k*m for k,m in zip(ws,(0,2,4)))
            assert cdf(F(25),ws,boxes)==6
            print("center, mass at positions <=2, total",
                  str(x),str(cdf(F(2),ws,boxes)),6)
    n=0
    for ia,ib in product(range(1,9),repeat=2):
        a,b=F(ia,4),F(ib,4)
        l,r=flows(a,b)
        if l==r:
            assert a==b==1
            continue
        i=0 if a!=1 else 2
        c=[F(0)]*3
        c[i]=1/(r[i]-l[i])
        c[1]=-l[i]*c[i]/l[1]
        boxes=[interval(x,1,F(1,100)) for x in c]
        assert cdf(F(1,2),l,boxes)==1 and cdf(F(1,2),r,boxes)==0
        n+=1
    print("full unit discrepancies on positive-width boxes",n)


if __name__=="__main__":
    main()
