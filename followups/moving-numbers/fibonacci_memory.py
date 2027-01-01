"""Count states exactly and synthesize a word for each target. No floats in the codebook."""
from hidden_order import A, B, hit


def fibs(n):
    f=[0,1]
    for j in range(2,n+2):
        f.append(f[-2]+f[-1])
    return f


def encode(n,a):
    f=fibs(n)
    assert n>=1 and 0<=a<=f[n]
    letters=[]
    for j in range(n,1,-1):
        if a<=f[j-1]:
            letters.append(B)
            a=f[j-1]-a
        else:
            letters.append(A)
            a=f[j]-a
    return [A if a else B]+letters[::-1]


def fold(word):
    x=word[0]
    for y in word[1:]:
        x=hit(x,y)
    return x


if __name__=="__main__":
    count=0
    for n in range(1,17):
        f=fibs(n)
        for a in range(f[n]+1):
            assert fold(encode(n,a))==(f[n-1],a,f[n]-a)
            count+=1
        if n in (2,3,6,12,16):
            print("inputs, possible words, distinct packets, emitted particles",n,2**n,f[n]+1,f[n+1])
    print("targeted packets",count)
