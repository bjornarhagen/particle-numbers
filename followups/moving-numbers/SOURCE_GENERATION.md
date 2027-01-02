# Can one ordinary preparation supply a reference for every occupied slot?

Experimental lower bound · [A nine-weight example](HEAVY_LIGHT.md) · [Blank slots](BLANK_STOCK.md) · [Verifier](source_generation.py) · [Control](source_potential.py)

**One input weight cannot guarantee one spendable identity per particle in this preparation class.** We allow arbitrary routing and count each identity only once.

A source makes a finite positive sum of ordinary products LXR with fixed basis factors, separately or pooled. Each costs w(L)w(R) times the input weight W. The source must release one I into a separate collector for each of N input particles. It may have extra stock of total weight o(M) when all M slots are full. The collector cannot lend its particles back to the source. Each release takes an actual I out of circulation in the source.

Assign the potential Φ(i,a,b,c) = 2i + a + 3b + 3c. Every ordered contact has nonpositive change. In order I,A,B,C the changes are

    −2 −2 −2 −2
    −2  0 −1 −1
    −2 −1  0  0
    −2 −1  0  0.

Each release costs two potential units. Every term has a positive integer price. A preparation priced at one therefore consists of a single product with both outside factors light. It permutes I and A. Some pure light input of size M becomes M copies of A. Its potential is M and the extra stock contributes at most twice its weight. To fund M releases one needs at least M/2 additional weight on this input. With no stock, disjoint AA contacts attain exactly floor(M/2).

The verifier obtains the array from the binary table. The control optimizes all contacts and all choices of when to release I for 495 packets through size eight, finding 45 cases of equality with the rounded potential bound.

The obstruction applies to making the reference alone. Recovering the hidden counts may cost more. An external device able to stamp one receipt on any arrival could do that bookkeeping trivially. A monitor allowed to reuse a catalyst as a pulse, or to treat locations as different numerical credits, is a different problem. The bound concerns a full tray, so a supply of blank markers for genuinely unused slots does not help.
