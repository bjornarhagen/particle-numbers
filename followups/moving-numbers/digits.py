"""From arithmetic-compatible readings to ordinary signed integers."""


def expansion(n,q):
    assert q>=2
    a=[]
    while n:
        a.append(n%q)
        n=(n-a[-1])//(-q)
    return a or [0]


def evaluate(a,z):
    return sum(k*z**i for i,k in enumerate(a))


for q in range(2,10):
    words=set()
    for n in range(-1500,1501):
        a=expansion(n,q)
        assert all(0<=j<q for j in a) and evaluate(a,-q)==n
        words.add(tuple(a))
    assert len(words)==3001
    print("digits",q,"signed checks",len(words),"longest",max(map(len,words)))
    for r in range(1,q):
        assert evaluate([r,1],-r)==0
    for r in range(q+1,q+9):
        assert q not in {i%r for i in range(q)}
print("small-magnitude ambiguity and large-magnitude residue exclusions passed")
