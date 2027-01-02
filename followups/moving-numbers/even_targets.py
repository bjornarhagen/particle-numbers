"""Number of active types for schedule-independent first arrival at a threshold."""
from signal_cost import binary_set
from unscheduled_sums import best


def optimal(T):
    return T.bit_length()-1+bin(T).count("1")


def blocked(T,j):
    Q,r=divmod(T,1<<j)
    return j+Q+bin(r).count("1")


if __name__=="__main__":
    for T in range(1,33):
        assert len(best(T)[1])==optimal(T)
    for T in range(1,4097):
        assert len(binary_set(T))==optimal(T)
        assert optimal(2*T)==optimal(T)+1
        assert optimal(2*T+1)==optimal(T)+2
        for j in range(T.bit_length()):
            assert blocked(T,j)>=optimal(T)
            assert (blocked(T,j)==optimal(T))==(T>>j<=3)
    for T in (1,2,3,7,15,16,23,31,33,63,1023,1024):
        print("target, optimum, cost for highest three possible stops",T,optimal(T),
              [blocked(T,j) for j in range(max(0,T.bit_length()-3),T.bit_length())])
