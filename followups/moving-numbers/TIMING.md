# What does a delivery marker guarantee?

Experimental · [Timing replay](guard.py) · [Independent check](guard_check.py) · [Basic marker](READERS.md)

A single high marker distinguishes a completely absent input from a delivered zero under the prescribed launch. It can accept a wrong answer. For A=2, B=1+x+x² and degree limit two, shift the left-moving train one site left. The receipt is still one but the product coefficients become 1,0,1,0,0 instead of 2,2,2,0,0.

## Protect the first meeting

Suppose each sender either omits its entire input or translates its entire train by −1, 0 or +1 sites in both starting rows. Let d be the payload degree limit. Set L=max(3,d+2) and R=L+2d+4. Send

    A+x^R        and        1+x^L B+x^(R+L).

Use the [launch convention](POLYNOMIAL.md) with degree R+L and room for two extra pulses per side. Correct timing gives

    A + x^L AB + x^R + x^(R+L)(A+B) + x^(2R+L).

The isolated coefficient at R comes from the two leading pulses. Look for exactly one unit in the three positions centered at R. If it appears at R+s, read every other range shifted by s. If absent or ambiguous, reject the run. Always finish the observation window. A marker can arrive before the rest of the data.

## Why it works

For equal-parity shifts u,v, all holds survive. Their locations all shift by (u+v)/2, including the leading one. For opposite parity the central diagonal of the delay table disappears. All other diagonals still have unit delay. Before meeting j, pulse i on the right-moving train has waited j ticks minus one if i<j. Its partner has waited i ticks minus one if j<i. Substituting gives the contact position for i≠j as

    pᵢ + qⱼ + (u+v+sign(j−i))/2.

It differs from the intended position by at most one. No other contact can reach the three-site check window. The nearest term above R starts at least three sites away and the product ends four below R. Without both trains there are no holds. Thus the check rejects opposite-parity shifts and whole omissions, and realigns equal-parity shifts. It does not protect individual pulses or arbitrary changes in the launch geometry.

The first version used L=d+2. At d=0, A=3, B=1 and shifts (−1,0), a spurious unit reached the old window at 7 next to R=6. The extra space at degree zero fixes that specific defect. The [replay](guard.py) covers 324 degree-one cases and 144 constant cases. The [event check](guard_check.py) reproduces the old failure and tests 7,371 translated examples under the corrected rule.

## The last event is a separate question

The high marker in the [simple two-band launch](READERS.md) can finish before other coefficients. The [completion test](finish.py) asks a different question from the shift test. It assumes the nominal launch, preserves the original nonnegative coefficient bands and adds one more right mover. Use the original marker J=2d+1 and give this extra unit exponent −J−1. Its contacts occur only on negative edges. It is last in its train. The opposite marker J is last in its own train. Only this pair meets at −1.

The contact time D+i+j−pᵢ+qⱼ increases strictly with either index. For n,m total units including markers, the last first-contact tick is therefore T=D+n+m+2J−1. A gap above one normalized unit at −1 detects it. No earlier contact is possible there. All nonnegative contacts have already contributed both rows by this tick. The extra contact test is a nonlinear stop signal. It does not enter any coefficient.

The full linear position reading must still include singly passing units. After its hold at −1 the last right mover reaches edge 2J+1 at T+2J+3. All the nonnegative positions needed for measurement have then been visited. Edge 2J+1 is clear, so use it as the reference instead of −1. Stopping one tick earlier would omit the last reference visit.

In tests with three binary payload digits per input, the first high marker contact preceded the terminal signal in all 64 input pairs with the extra pulse. Eighty-one pairs with redundant coefficients also passed. The [event calculation](finish_check.py) independently checks timing up to degree three. Whole omissions need a timeout. Neither marker establishes arbitrary packet integrity. This test does not combine the two distinct timing protocols.
