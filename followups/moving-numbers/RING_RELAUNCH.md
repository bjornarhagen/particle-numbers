# A shorter argument if the observer can record two times

Experimental · [Fifth derivatives](RING_PACKET.md) · [Terminal-only proof](RING_SIX.md) · [Verifier](ring_relaunch.py) · [Control](ring_relaunch_check.py)

A different route resolves the two cancellations using event timing. Select runs whose first visible loss occurs in [0,ε] and restart the measurement at that event. Take the limit ε→0. At positive initial visible rate, paths with a preceding hidden event or hop have conditional probability O(ε). Each of the d=L(L+2H−1)/2 visible pairs is equally likely. Their shared location is uniform, independent of every other starting site. Each visible reaction leaves a single particle there. Thus the resulting locations are again independent uniform with L′=L−1,H′=H. This argument is specific to the initial limit.

The conditional fifth contrasts determine expectations because a and bc enter linearly and the baseline depends only on L′,H′. Counting the possible reactions gives

    E[a′] = a−a(a−1+H)/d
    E[b′c′] = bc(1−2a/d)+aH(H−1)/(2d).

An AA pair costs two A and A-heavy costs one. An A-heavy contact flips the heavy half the time. Summing the product changes for flipping a B or C gives the second equation.

When L=H≥2 the original S contrast determines bc. After the event the J coefficient is −DH/2. Successive differences of the first expectation are 1−(2a+H)/d>0 for a=0,…,H−1. This gives a. When L=6n+19(H−2) with H≥2 the original J contrast determines a. The new S coefficient is −D. Since d>2a, the second expectation determines bc.

This proof uses an additional timing observation and an ideal limit. The independent terminal-only result needs neither event selection nor a reset clock. Seeing whether the two methods agree is a way to test the assumed initial positions.
