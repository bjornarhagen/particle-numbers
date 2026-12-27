"""216. Test prime-power projection ranks, possible supports and false positives."""
from pathlib import Path
import csv


HERE = Path(__file__).resolve().parent
SIZES = [(5,25),(7,49),(11,121),(13,169),(17,289),(19,361),(23,23),(29,29)]
A = (0,1,5)
S = {-5,-4,-1,1,4,5}
INDICES = sorted(S|{0})
SHIFTS = [(5,-4),(4,-5),(1,-5),(1,0),(0,1)]


def save(name,cols,rows):
    with (HERE/(name+".csv")).open("w",newline="") as out:
        w = csv.writer(out,lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(rows)


def rank(p,rows):
    basis = {}
    for row in rows:
        for i in range(len(row)):
            if row[i]%p==0:
                continue
            if i in basis:
                row = [(a-row[i]*b)%p for a,b in zip(row,basis[i],strict=True)]
            else:
                basis[i] = [a*pow(row[i],-1,p)%p for a in row]
                break
    return len(basis)


def ranks():
    for p,m in SIZES:
        assert all((a+t)%m not in A and (a-t)%m not in A
                   for t in range(m) if t not in {u%m for u in INDICES} for a in A)
        for alpha in range(1,p):
            W = [[pow(alpha,u,p)*int((a+sign*u)%m in A)
                  for sign in (1,-1) for a in A] for u in INDICES]
            D = [[sum(x[i]*y[i+3]-y[i]*x[i+3] for i in range(3))%p
                  for y in W] for x in W]
            assert not any(D[INDICES.index(0)])
            scale = []
            for u,v in SHIFTS[:3]:
                j = INDICES.index(u)
                k = INDICES.index(v)
                x = sum(int((a+u)%m in A and (a-v)%m in A)-
                        int((a-u)%m in A and (a+v)%m in A) for a in A)
                scale.append(D[j][k]*pow(x,-1,p)%p)
            lone = sum(rank(p,D+[[int(i==j) for i in INDICES]])==rank(p,D)
                       for j in INDICES)
            yield p,m,alpha,rank(p,W),rank(p,D),lone,*scale,int(len(set(scale))==1)


def spaces(p):
    for x in range(p):
        for y in range(p):
            yield (1,x,y)
    for y in range(p):
        yield (0,1,y)
    yield (0,0,1)


def support(p,m,v):
    # Edges propagate nonzero ratios. A forced zero or a cycle whose
    # ratios fail to multiply to 1 kills a whole connected component.
    edges = [[] for _ in range(m)]
    zero = set()
    root = A[v.index(1)]
    outside = set(range(m))-{j%m for j in S}
    for j in outside:
        source = (j+root)%m
        for a,b in zip(A,v):
            dest = (j+a)%m
            if b==0:
                zero.add(dest)
            elif a!=root:
                edges[source].append((dest,b))
                edges[dest].append((source,pow(b,-1,p)))
    free = 0
    occupied = 0
    unseen = set(range(m))
    while unseen:
        start = unseen.pop()
        queue = [start]
        values = {start:1}
        ok = True
        for x in queue:
            if x in zero:
                ok = False
            for y,b in edges[x]:
                k = b*values[x]%p
                if y not in values:
                    values[y] = k
                    queue.append(y)
                    unseen.remove(y)
                elif values[y]!=k:
                    ok = False
        if ok:
            free += 1
            occupied += sum(1<<j for j in values)
    return free,occupied


def columns():
    for p,m in SIZES:
        for v in spaces(p):
            yield (p,m,*v,*support(p,m,v))


def shifted(m,s,t):
    return {(i+t)%m for i in s}


def samples(p,m,h):
    ref = {(i,i%h) for i in A}
    mirror = {(-i%m,-j%h) for i,j in ref}
    all_pairs = {(i,j) for i in range(m) for j in range(h)}
    if h==2:
        fake = {(i,0) for i in range(m)}|{(i,1) for i in A}
    else:
        add = [j for j in range(h) if j not in A][:p]
        fake = ref|{(i,j) for i in range(m) for j in add}
    return {"target":ref,"mirror":mirror,"opposite":all_pairs-ref,
            "both":all_pairs-mirror,"extra":fake}


def defect(c,x,u,v):
    m = len(c)
    return sum(c[i]*(x[(i+u)%m]*x[(i-v)%m]-x[(i-u)%m]*x[(i+v)%m])
               for i in range(m))


def controls():
    for p,m in SIZES:
        assert {(a-b)%m for a in A for b in A}=={j%m for j in INDICES}
        for a,pair in zip(A,[(0,6),(1,4),(-4,5)]):
            assert set.intersection(*(shifted(m,S,b) for b in A if b!=a))==shifted(m,pair,0)
        U = shifted(m,S,5)
        assert (U|shifted(m,U,1))&shifted(m,U,-4)=={0,2,5,6}
        for h in [2,2*(p-1 if p%3==2 else p+1)]:
            for label,mask in samples(p,m,h).items():
                c = [0]*m
                x = [0]*m
                for i,j in mask:
                    c[i] += 1
                    x[i] += (-1)**j
                # The projected list is an affine shift of a
                # three-point indicator or its reflection.
                b = min(c)
                delta = 1 if label in ("target","mirror","extra") else -1
                direction = -1 if label in ("mirror","both") else 1
                shape = shifted(m,(direction*a for a in A),0)
                assert all(t==b+int(delta<0)+delta*int(i in shape)
                           for i,t in enumerate(c))
                for u,v in SHIFTS:
                    yield p,m,h,label,u,v,defect(c,c,u,v),defect(c,x,u,v)%p


if __name__=="__main__":
    save("ranks","p M alpha span rank coordinates scale1 scale2 scale3 uniform",ranks())
    save("columns","p M v0 v1 v5 dimension support",columns())
    save("controls","p M h label u v projected mixed",controls())
