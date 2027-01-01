"""A path, paired detector lines and four carrier lines, one uninterrupted run."""
from itertools import product
from polynomial import prepare, encode, UNIT as M
from probes import nearest, force
from bounded import edge_kick


def drift(path,v):
    for i in range(len(path)-1):
        h=path[i+1]-path[i]
        v[i]+=h
        v[i+1]-=h
    return [z+u for z,u in zip(path,v)]


def pulses(c,d,k):
    assert len(c)<=d+1 and all(isinstance(z,int) and 0<=z<=k for z in c)
    return [int(t<z) for z in list(c)+[0]*(d+1-len(c)) for t in range(k)]


def machine(a,b,c,d,k,early=0,plain=False,amp=1,swap=False,trace=False):
    """Returns raw differences at one final time, before coefficient decoding."""
    assert k>=1 and max(len(a),len(b))<=d+1 and max(sum(a),sum(b))<=k
    stream=pulses(c,d,k)
    S=len(stream)
    s=S+1
    first=4*d+2*k+8+s-early
    read_time=first+S+1
    T=read_time+early
    assert first>0
    w=T+2*d+5
    sites=range(w-1,w+2*d+2)
    rails=2*len(sites)
    B=1+4*k*T*(T+1)
    cap=k*T+abs(amp)
    P=1+2*T*(len(sites)+2)*(4*cap+cap**3)
    # Physical positions use the same 1/(BP) grid everywhere.
    r=encode(a,-1,2*d+4)
    l=encode(b,1,2*d+4)
    past,x=[[z*B*P for z in prepare(w,r,l,t)] for t in (-1,0)]
    v=[z-y for z,y in zip(x,past)]
    lines=[[0]*(T+3) for _ in range(rails)]
    def carrier(sign,t):
        return [sign*amp*P*(stream[j] if 0<=j<S else 0)
                for j in range(t-T-2-first,t+T+3-first)]
    signs=[1,-1,0,0]
    for sign in signs:
        lines.append(carrier(sign,0))
    speed=[[0]*(T+3) for _ in range(rails)]
    for i,sign in enumerate(signs):
        speed.append([z-y for z,y in zip(lines[rails+i],carrier(sign,-1))])
    momentum=sum(v)+sum(map(sum,speed))
    impulses=[]
    for t in range(read_time):
        for i in range(len(x)-1):
            h=x[i+1]-x[i]
            f=h if plain else B*P*force(h,B*P)
            v[i]+=f
            v[i+1]-=f
        diff=[]
        for j in range(rails):
            i=sites[j//2]
            q=P*nearest(x[i]-lines[j][0],M*B*P)
            v[i]-=q
            speed[j][0]+=q
            total=0
            for m in range(2):
                h=rails+2*(j%2)+m
                z=nearest(lines[h][T+2]-lines[j][s],P)
                assert abs(z)<=cap
                f=edge_kick(24*z,24,cap)
                if swap:
                    f=4*z
                speed[h][T+2]-=f
                speed[j][s]+=f
                total+=f
            diff.append(total)
        if trace:
            impulses.append([u-z for u,z in zip(diff[::2],diff[1::2])])
        assert sum(v)+sum(map(sum,speed))==momentum
        x=[z+u for z,u in zip(x,v)]
        lines=[drift(y,m) for y,m in zip(lines,speed)]
    def difference(r):
        val=[y[s+r]-y[s+r+2] for y in lines[:rails]]
        return tuple(u-z for u,z in zip(val[::2],val[1::2]))
    out=[difference(S-j) for j in range(S)]
    if trace:
        assert not any(map(any,impulses[:first]))
        for j,row in enumerate(out):
            assert tuple(impulses[first+j])==row
    return out,(read_time,B,P,len(x)+sum(map(len,lines)))


def read(rows,d,k):
    result=[0]*(3*d+1)
    for j,row in enumerate(rows):
        baseline=row[1]-row[0]
        for i in range(2*d+1):
            result[i+j//k]+=baseline-row[i+2]+row[i+1]
    return tuple(result)  # twelve times the coefficients


def oracle(a,b,c,d):
    out=[0]*(3*d+1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            for r,w in enumerate(c):
                out[i+j+r]+=12*u*v*w
    return tuple(out)


def main():
    words=[(0,),(1,),(0,1),(1,1),(2,1)]
    n=0
    for a,b,c in product(words,repeat=3):
        rows,stats=machine(a,b,c,1,3,trace=True)
        assert read(rows,1,3)==oracle(a,b,c,1)
        n+=1
    print("degree one, full closed evolution",n)
    print("ticks, B, P, masses",stats)
    a,b,c=(2,1),(1,2),(2,1)
    for settings in [{},{"plain":True},{"swap":True},{"early":12},{"amp":2}]:
        rows,stats=machine(a,b,c,1,3,trace=True,**settings)
        out=read(rows,1,3)
        print("control and twelve times product",settings,out)
        if settings.get("plain") or settings.get("swap"):
            assert not any(out)
        if settings.get("amp"):
            assert out==tuple(4*z for z in oracle(a,b,c,1))
        if settings.get("early"):
            assert out!=oracle(a,b,c,1)
    for a,b,c in [((0,1,1),(2,1),(1,0,3)),((1,2,1),(2,0,2),(0,2,1))]:
        rows,stats=machine(a,b,c,2,4,trace=True)
        assert read(rows,2,4)==oracle(a,b,c,2)
        print("degree two, twelve times product",read(rows,2,4),stats)


if __name__=="__main__":
    main()
