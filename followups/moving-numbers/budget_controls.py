"""Price all adjacent splits, including balanced trees. Check actual counts."""
from weight_cost import SIX
from whole_word import packet
from three_readings import BINARY
from composite_inputs import LETTERS
from budgeted_words import pure, extra, work


def best(N,n):
    costs=[0,0]
    for k in range(2,n+1):
        costs.append(min(costs[i]+costs[k-i]+N(i)*N(k-i) for i in range(1,k)))
    return costs


if __name__=="__main__":
    for T,letter,N in ((SIX,SIX[0][1],pure),(BINARY,LETTERS[0],extra)):
        state=T[0][0]
        for k in range(1,21):
            state=packet(T,state,letter)
            assert sum(state)==N(k)
        costs=best(N,20)
        assert all(c<=work(N,n) for n,c in enumerate(costs) if n>0)
        print("best contact counts at 6, 12, 20",costs[6],costs[12],costs[20])
