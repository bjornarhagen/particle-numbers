"""Optimal waiting-state count. The symbol -1 means a match is impossible."""
def width(T,K,m):
    return min(m+1,K,2*T-m+2)


def minimum(T,K):
    assert 2<=K<=T+1
    return 2*T*K-K*(K-1)//2-(K-2)*(K-3)//2+2


def advance(T,K,s,is_A):
    m,r=s
    m+=1
    if r>=0:
        r=(r-is_A)%K
        if r>2*T-m:
            r=-1
    if m==2*T:
        return "equal" if r==0 else "different"
    return (m,r)


def verify(T,K):
    live={(0,0):(0,T%K)}
    for m in range(2*T):
        assert len(set(live.values()))==width(T,K,m)
        nxt={}
        for (a,b),state in live.items():
            for symbol in (0,1):
                i,j=a+symbol,b+1-symbol
                if max(i,j)>T+K-1:
                    continue
                v=advance(T,K,state,symbol)
                if (i,j) in nxt:
                    assert nxt[i,j]==v
                nxt[i,j]=v
        live=nxt
    assert all(v==("equal" if i==T else "different") for (i,j),v in live.items())
    assert 2+sum(width(T,K,m) for m in range(2*T))==minimum(T,K)


if __name__=="__main__":
    for T in range(1,25):
        for K in range(2,T+2):
            verify(T,K)
    for T,K in ((1,2),(3,4),(17,8),(95,16),(155485135,4096)):
        s=minimum(T,K)
        print("T, K, states, bits",T,K,s,(s-1).bit_length())
