"""Feed complete records into other records. Integer positions and fixed pair links."""
from itertools import product
from polynomial import encode,prepare,UNIT as M
from probes import nearest,force


def add(v,i,z):
    v[i]=v.get(i,0)+z


def weights(lines,d):
    out=[]
    for j in range(2*d+1):
        v={}
        for i,z in ((j+2,1),(j+1,-1),(1,-1),(0,1)):
            add(v,lines[i],z)
        out.append({i:z for i,z in v.items() if z})
    return out


def combine(rows,base):
    result={}
    for j,row in enumerate(rows):
        for i,x in row.items():
            add(result,i,x*base**j)
    return {i:x for i,x in result.items() if x}


def cube(z):
    return 4*z+z**3


def build(operands,d,k,base=None,reserve=0):
    """Each entry is a pair of packets on an independent arithmetic path.
    With base=None propagate all coefficients, otherwise use the chosen evaluation.
    """
    assert len(operands)>=2 and k>=1
    levels=len(operands)-1
    e=4*d+2*k+8
    s=e+levels+reserve+3
    t0=s+e
    T=t0+levels+reserve
    w=T+2*d+4
    linesize=2*T+5
    x=[]
    past=[]
    paths=[]
    wires=[]
    eyes=[]
    layers=[]
    inputs=[]
    n=2*d+3
    def path(a,b):
        assert max(len(a),len(b))<=d+1 and max(sum(a),sum(b))<=k
        r=encode(a,-1,2*d+4)
        l=encode(b,1,2*d+4)
        i=len(x)
        x.extend(prepare(w,r,l,0))
        past.extend(prepare(w,r,l,-1))
        paths.append(range(i,len(x)-1))
        return i+w-1
    def group(start):
        taps=[]
        for i in range(n):
            j=len(x)
            x.extend([0]*linesize)
            past.extend([0]*linesize)
            wires.append(range(j,j+linesize-1))
            eyes.append((j,start+i))
            taps.append(j+s)
        rows=weights(taps,d)
        return [combine(rows,base)] if base is not None else rows
    rows=group(path(*operands[0]))
    inputs.append(rows)
    history=[rows]
    for ab in operands[1:]:
        start=path(*ab)
        links=[]
        result=[{} for _ in range(len(rows)+(0 if base is not None else 2*d))]
        for q,y in enumerate(rows):
            for side in (1,-1):
                rx=group(start)
                taps=sorted(set().union(*(r.keys() for r in rx)))
                for i in taps:
                    for j,b in y.items():
                        links.append((i,j,side*b))
                for p,row in enumerate(rx):
                    for i,a in row.items():
                        add(result[p+q],i,-side*a)
                        add(result[p+q],i+2,side*a)
                if q==0 and side==1:
                    inputs.append(rx)
        layers.append(links)
        rows=[{i:a for i,a in row.items() if a} for row in result]
        history.append(rows)
    # All sizes are chosen from the graph, time and input capacity.
    fan=max(sum(j==i for _,j in eyes) for _,i in eyes)
    B=1+4*fan*k*T*(T+1)
    scales=[B]
    limits=[]
    for links in layers:
        degrees={}
        for i,j,b in links:
            add(degrees,i,1)
            add(degrees,j,1)
        bias=max(abs(b) for i,j,b in links)
        cap=2*(k*T+1)*(scales[-1]//B)
        limit=2*cube(cap+bias)
        ratio=1+16*T*max(degrees.values())*limit
        scales.append(scales[-1]*ratio)
        limits.append(cap)
    return dict(x=x,past=past,paths=paths,wires=wires,eyes=eyes,layers=layers,
                scales=scales,limits=limits,T=T,t0=t0,history=history,inputs=inputs)


def evolve(data,flat=False,early=0,hook=None):
    scales=data["scales"]
    G=scales[-1]
    B=scales[0]
    x=[z*G for z in data["x"]]
    v=[z-y*G for z,y in zip(x,data["past"])]
    momentum=sum(v)
    for t in range(data["T"]-early):
        if hook is not None:
            hook(t,x,v)
        for path in data["paths"]:
            for i in path:
                f=G*force(x[i+1]-x[i],G)
                v[i]+=f
                v[i+1]-=f
        for i,j in data["eyes"]:
            f=(G//B)*nearest(x[j]-x[i],G*M)
            v[i]+=f
            v[j]-=f
        for line in data["wires"]:
            for i in line:
                h=x[i+1]-x[i]
                v[i]+=h
                v[i+1]-=h
        for level,links in enumerate(data["layers"]):
            unit=G//scales[level]
            strength=G//scales[level+1]
            for i,j,b in links:
                h=nearest(x[j]-x[i],unit)
                assert abs(h)<=data["limits"][level]
                f=strength*((cube(h+b)-cube(b)) if not flat else 4*h)
                v[i]+=f
                v[j]-=f
        assert sum(v)==momentum
        x=[z+u for z,u in zip(x,v)]
    if hook is not None:
        hook(data["T"]-early,x,v)
    return [sum(a*x[i] for i,a in row.items()) for row in data["history"][-1]]


def multiply(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def main():
    words=[(0,0),(1,0),(0,1),(2,1),(1,1)]
    trials=0
    for a,b in product(words,repeat=2):
        for c,h in [((1,1),(2,1)),((0,1),(1,0))]:
            data=build([(a,b),(c,h)],1,3)
            target=multiply(multiply(a,b),multiply(c,h))
            assert evolve(data)==[48*t for t in target]
            trials+=1
    print("two source products, coefficient by coefficient",trials)
    data=build([((2,1),(1,2)),((1,1),(0,1))],1,3)
    print("ticks, masses, scales",data["T"],len(data["x"]),data["scales"])
    print("raw coefficients",evolve(data))
    control=evolve(data,flat=True)
    assert not any(control)
    print("linear control",control)
    print("early",evolve(data,early=11))


if __name__=="__main__":
    main()
