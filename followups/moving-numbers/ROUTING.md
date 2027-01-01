# The calculation in the wiring

Experimental · 1 January 2027 · [Bit product and notation](PRODUCT.md) · [Table](table.py) · [Path](path_product.py)

**A fixed reader can report both signed addition and multiplication.** Exactly the same hardware budget also realizes an arbitrary finite table. Correct arithmetic alone is weak evidence if we assigned every answer to an output port.

## What the connections supply

Give A four possible codes with values −1, 0, 0, 1. Give B eight possible codes combining the same choices with a choice of operation. Activate exactly one row and one column in each frame, including the repeated padding frame. Wire each of the 32 intersections to the output labeled with the desired answer. Five output sites represent −2 through 2. The same weighted sum of those positions reads the answer every time.

This uses 197 sites, 64 driven contacts and 512 links. Run `python3 -B table.py`. In 2,348 frames per test the ordinary table and a seeded arbitrary table both work. A passive mixer distinguishes two codes for zero with positions −3 and −1 while their ordinary readings agree. Moving the four corresponding links of one table entry suffices to make that distinction affect the ordinary answer too. A label has consistent arithmetic exactly when the table is constant over all its representatives for both inputs.

### Check for an arbitrary rectangular table

For m rows and n columns, use four banks with the [bit product](PRODUCT.md) delays and reflections. Share U and S along each row and V down each column. At intersection (i,j) let a and b be the row and column indicators. The local positive positions X=2(a+b), U=1+2a+10Da, S=4a−1 and V=1+7b+10Db are unchanged. D denotes a centered second difference. The kicks at U, S and V become

    2(1+n)Da + 10D²a
    4Da + a − 1
    (7+2m)Db + 10D²b + m b.

Each mixer sends ab in its local orientation. All the links meeting the same answer port represent mutually exclusive events, so every answer stays binary. The reaction on each U is −2nDa. The reaction on S sums to 1−a because exactly one column is active. Each V receives −m(2Db+b). The claimed positions now follow by the same induction as in the bit proof. Begin at the positions for constant padding with zero velocities. Even the idle state costs preparation.

## Can a product travel after the interaction?

A second experiment transmits a binary product one link per tick along a path of any chosen length L ≥ 1. The interior has no drive. Both ends use separately filtered inputs, including delayed inputs at the far end.

Write k=t−3 and P[k]=A[k]B[k]. Site j has position 45j+P[k−j]. A second path carries A(1−B). The constant 45 is the first positive integer spacing where F(44), F(45), F(46) have consecutive values with unit slope, here 13, 14 and 15. In the interior the two baseline forces cancel. The remaining equation is the ordinary discrete wave update

    u[j,t+1] = u[j−1,t] + u[j+1,t] − u[j,t−1].

A translated signal satisfies it exactly. This is a standard property of the sampled wave equation. See [Smith on waveguides and finite differences](https://arxiv.org/abs/physics/0407032).

At each end, add two fixed driven anchors shared by both paths. Place the left anchors at −29 and the right ones at 45L+30. F(29)=F(30)=7, so each anchor applies a constant force on either binary state. Constant kicks of −14 on the left anchors and +14 on the right anchors hold them still.

For U=P[k−j], write U⁺ and U⁻ for its next and previous values. After balancing the constant force, the left edge gives U⁻−U and the right end's edge gives U⁺−U at their respective ends. Supply the missing differences with the following four product banks. Shift the banks at the far end by 45L.

| End | Positive bank delay | Negative bank delay | Extra contribution |
|---|---:|---:|---|
| Left | 0 | 1 | U⁺−U |
| Right | L+2 | L+1 | U⁻−U |

Each endpoint therefore gets its correct second difference. The first trial put the far banks one tick early and erased the arrival. In the corrected circuit their contribution for a given input comes **after** that input first reaches the far end. Omitting it allows false repeats. Continuing to transmit needs a synchronized record of the original inputs out to L+6 ticks. The cost is 2L+30 sites, 2L+40 links and 20 driven contacts. This circuit does not supply an independent receiver with no access to input history.

Run `python3 -B path_product.py`. The replay checks lengths 1 through 96 at six selected sizes with 2,024 frames each. It also changes the spacing, cuts a link, freezes its force at the baseline, changes an anchor impulse, substitutes a rounded linear force and shifts the far bank clock both ways. The simple slope 1/5 control from the bit experiment already fails at rest here. The path only uses a finite set of force values. Other force laws agreeing on those values give the same trajectories.
