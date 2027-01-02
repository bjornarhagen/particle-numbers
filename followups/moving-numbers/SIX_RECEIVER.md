# Does the same observation principle work on a second table?

Experimental transfer · [Six-weight writer](WEIGHT_COST.md) · [First reader](ONE_VIEW.md) · [Verifier](six_receiver.py) · [Control](six_progress.py)

**Yes, with an extra condition on the direction of individual contacts.** The six-weight model reads W=i+6a+6b+15c. The positive reading still respects ordinary addition and multiplication. Here some local interactions increase the reading. The four experiments use those increases as well as a decrease.

Prepare four complete samples, recording their starting weights before local contacts. The first gives W+1. In this table an ordered AB contact consumes one A and one B to produce 3I+3A+C. It removes one B, keeps A available and raises the weight by 24. The reverse BA removes one A and keeps B available. II lowers weight by one.

| Preparation | Only enabled cell | Progress measured from the start | Final count |
| --- | --- | --- | --- |
| X+I | II | Weight decrease | i |
| X+B | BA | Weight increase divided by 24 | a |
| X+A | AB | Weight increase divided by 24 | b |
| CX+A | AB | Weight increase divided by 24 | q=2a+3b+10c |

The last row follows from the B column of the four outputs CI, CA, CB, CC. CX is a full ordinary product before the local stage. The I,A,B seeds guarantee the intended partner is available.

Wait until the progress totals with coefficients 2,6,3,3 reach 2W. This is safe because

    2i+6a+3b+3q=2W

and every coefficient is strictly positive. At that point c=(q−2a−3b)/10. The verifier uses the literal second table on 625 inputs. The control exhausts intermediate count combinations on 81 small packets.

The factor 24 is 6²−2·6, fixed by this choice of letter weight and consumption of both inputs. A sensor that needs to see individual arrivals is unnecessary. Directional control is substantial here. If both AB and BA are possible, one contact can renew the very stock the next one consumes. The finite-work proof then fails.
