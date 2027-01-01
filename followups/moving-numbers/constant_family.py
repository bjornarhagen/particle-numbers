"""Vary the emission and compute exact numbers of reachable states."""
def totals(c,n):
    t=[0,1]
    for _ in range(2,n+1):
        t.append(t[-1]+c*t[-2])
    return t


def left_states(c,n):
    t=totals(c,n)
    s={0,1}
    for j in range(2,n+1):
        s={z-a for z in (t[j],t[j-1]) for a in s}
    return s


if __name__=="__main__":
    for c in range(1,13):
        for n in range(1,15):
            s=left_states(c,n)
            t=totals(c,n)
            if c<=2 or n<=2:
                assert s==set(range(t[n]+1))
            elif n==3:
                assert len(s)==4
            else:
                assert len(s)==3*2**(n-3)
            if c in (1,2,3,6) and n==12:
                print("emissions, packets, nonidentity particles",c,len(s),t[n])
