"""Find the encounters directly by bracketing signed distances in time."""
from math import pi, sin, cos
from packet_chain import graph
from return_orbit import layout, itinerary


def root(f,a,b):
    assert f(a)*f(b)<0
    for _ in range(64):
        m=(a+b)/2
        if f(a)*f(m)<=0:
            b=m
        else:
            a=m
    return (a+b)/2


if __name__=="__main__":
    tau,h=layout(graph)
    mid=pi*h/2
    def x(i,t):
        if i==len(graph):
            return graph[-1][0]*(h-tau[-1]-2*(t-mid))
        return graph[i][0]*(h*sin(t/h)-tau[i])
    found=[]
    for i,(_,edges) in enumerate(graph):
        for j,mode,sgn in edges:
            f=lambda t:graph[j][0]*(x(j,t)-x(i,t))
            for a,b in [(0,mid),(mid,2*mid)]:
                t=root(f,a,b)
                sign=1 if f(t+.001)>f(t-.001) else -1
                found.append((t,i,j,mode,sgn*sign))
            assert all(f(2*mid+2*mid*k/200)<0 for k in range(201))
    f=lambda t:x(len(graph)-1,t)-x(len(graph),t)
    t=root(f,0,4*mid)
    found.append((t,len(graph),len(graph)-1,"vertical",1))
    assert len(found)==len(itinerary(graph))
    for u,v in zip(sorted(found),itinerary(graph)):
        assert u[1:]==v[1:] and abs(u[0]-v[0])<1e-10
    print("independent crossings",len(found),"copy time %.7f period %.7f"%(mid,4*mid))
    # Each work oscillator returns to both its initial position and speed.
    for j,(s,_) in enumerate(graph):
        assert abs(x(j,4*mid)-x(j,0))<1e-10 and abs(s*cos(4*mid/h)-s)<1e-12
