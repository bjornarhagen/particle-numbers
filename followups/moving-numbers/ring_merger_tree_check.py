"""Compare the tree formula with the full spatial generator."""
from fractions import Fraction as F
from ring_merger_tree import direct, signal

if __name__ == "__main__":
    for n,w,alpha,kappa in ((3,"IA",2,3),(4,"AII",3,2),(5,"IIAA",1,1),(3,"IIIAA",1,1)):
        m = len(w)
        law = F(1,5), F(4,7), F(1,3), F(2,3)
        for j in range(m-1,m+3):
            a,b = [direct(n,w,law[:3]+(p,),j,None,alpha,kappa) for p in (law[-1],0)]
            observed = (a-b)*n**(m-1)/(alpha**2*kappa**m)
            assert observed == (signal(w,*law) if j==m+2 else 0)
        print("sites, word, scaled contrast",n,w,observed)
