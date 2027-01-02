# Can a sample supply its own reference?

Experimental · [Two labelled outlets](TWO_COPIES.md) · [Verifier](single_observer.py) · [Control](blind_pivot.py)

**Yes, if a contact can tell agreement from disagreement.** It recovers both group sizes up to one exchange. There is no stock of known B or C. It still requires a directed collision, selective routing, two locations for one reference particle and complete delivery.

Take X and XA as before. Put a single extra I at a selector, isolated from the collector. Allow it to contact one heavy particle from XA by IY → Y. The product enters location zero as the reference. The choice is arbitrary. If there are no heavy particles, the selector remains unused.

Allow the current reference P to meet any heavy Y in X, always in the order PY. All four possible products have the form

    I + A + opposite(P).

Send I to the collector. Move the new heavy to the other reference location. Send A to one of two passive bins. At location zero an agreement goes left. At location one a disagreement goes left. All other cases go right. The reference type changes every time, so the left bin always means agreement with the original selection. All three placements occur in the same step. No rule singles out B versus C.

Count the two reference locations with their donor room XA when weighing it. Let H=b+c. Collect all original I from X and XA, plus one per blank. This gives exactly M units including future releases, as in the [two-copy collector](TWO_COPIES.md). If a heavy comparison remains, either selection or a comparison is enabled. Thus the same flag proof applies. The weights are

    (a, i+2H, s, d),   {s,d}={b,c}.

The second reading includes the reference's weight two throughout its changes, excluding the selector. Read H=s+d, then subtract 2H from the second reading. Example (1,2,3,4) gives (2,15,3,4) or (2,15,4,3). The input cost increases by one I. All H comparisons now depend on one particle, introducing a serial delay.

## What did we have to supply?

Swapping B and C everywhere preserves the table, all weights, the initial selector and all routing decisions. Every run has a swapped run with identical weight observations. No such instrument can name the original labels. The two bins recover everything left after this unavoidable ambiguity.

If the rules also ignore agreement, replacing B and C by one heavy type is consistent with every entry, even with asymmetric stocks. With permissions, rates and routing depending only on these coarse types, the whole trajectory can be matched for any two packets with equal (i,a,H). In that case even (2,0) versus (1,1) in the heavy counts disappears. The agreement test is an actual extra input.

The verifier considers every reference choice and comparison order for 495 packets, through size eight. The control checks both table identities and all 4,072 heavy words with a possible reference through length ten. Omitting the change of routing at odd steps gives the wrong unordered pair in 3,214 cases. Already two B particles would look like one of each.
