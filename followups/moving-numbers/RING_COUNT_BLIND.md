# From the scale to the fractional values

Experimental reconstruction · [Method](RING_COUNT_DECODER.md) · [Two hidden tables](RING_FIVE_NEEDED.md) · [Middle stacks](RING_MIDDLE_STACK.md) · [Verifier](ring_count_blind.py) · [Control](ring_count_blind_check.py)

The decoder in this test receives only a function that returns a normalized earliest weight coefficient for a chosen placement. We simulate the function by enumerating shortest histories from the table, keeping the rule out of the decoding step. Both examples were known during design. This tests the information boundary in the implementation. It is not a blind external replication or an estimate from noisy samples.

| Setting | Count in each ten-name example |
| --- | ---: |
| Three particles | 100 |
| Four particles | 550 |
| Five particles, with one uniform input | 3 |
| Five particles, if expanded into named settings | 9 evaluations before removing duplicates |

At retention 2/3, the procedure returns ordinary count and a second reading in each case. The nonzero entries of that second reading are approximately (1, 0.005208333, 0.005208333) and (1, 0.010416667, 0.002604167). These match the exact values in the linked example. The code checks the values numerically after rational calibration.

## How to get the entries

Fix outside particles a, with a middle stack of one, two or three inputs. Write ρ for retention, dᵢ = D(a,i), Bᵢⱼ = D(a,ij) and Cᵢⱼₖ = D(a,ijk), all before retention. Use the normalized L of the linked derivation. The equations in increasing order of packet size are

    L₃ = 10 + 2ρ dᵢ
    L₄ = 76 + 4ρ² dᵢdⱼ + 4ρ Bᵢⱼ
    L₅ = 984 + 12ρ³ dᵢdⱼdₖ + 10ρ²(dᵢBⱼₖ+dⱼBᵢₖ+dₖBᵢⱼ) + 18ρ Cᵢⱼₖ.

In the triple stack the all-singleton crossing has six orders per direction. Each pair and singleton split has three plus two histories per direction. The one-block term has nine per direction. The constant counts all shortest histories. These formulas include repeated names because the particles are indexed separately. The terms are linear in each individual input, allowing one independent random input to stand for its mixture.

The control checks every one- and two-input row and 70 triple readings in two additional runs at retention 3/5. A prepared family allows a shortcut. At full retention if the ten-name form is already known, one five-particle setting [E][X X X][E] gives c(X)³ = (L−984)/9. This shortcut uses the known family. Subtracting two nearly equal quantities makes its precision requirements especially important.
