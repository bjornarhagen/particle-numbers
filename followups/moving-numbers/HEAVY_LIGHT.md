# How cheaply can the samples make their own count signals?

Experimental construction and restricted minimum · [Population reference](BLANK_STOCK.md) · [Binary table](THREE_READINGS.md) · [Verifier](heavy_light.py) · [Control](sample_lower_bound.py)

**Four prepared samples can release exactly three identity particles per original particle, without reading its weight first.** Their four remaining weights determine the entire original packet. The preparation costs nine times the input weight in the model below. This buys a physical change of interface. A released identity is itself an input to another collision.

Let X=(i,a,b,c), N=i+a+b+c, W=i+a+2b+2c. Products here are ordinary ordered products with the binary table. Keep four locations separate. Every I in a sample can be taken by the collector. Only the last two samples also permit BB → I+A+C. B counts there begin even. No other local changes occur.

| Sample | Starting weight | Identities made available | Final weight |
| --- | ---: | ---: | ---: |
| X | W | i | W−i |
| 2XA | 2W | 2a | 2W−2a |
| 2X | 2W | 2i+b | 2W−2i−b |
| 2XC | 4W | a+2b+3c | 4W−a−2b−3c |

The last row uses XC with I count b+c and B count a+c. Each BB preserves the positive weight and creates one I. In total the identities number 3N. These are actual particles in the samples. The collector must take each one exactly once. A later experiment tests the collector separately.

## The four remaining weights suffice

Name the first final weight p, half the second q, the third r and the fourth s. Then

    b = 2p−r
    c = (4q+3p−8b−s)/9
    a = p−2b−2c
    i = q−2b−2c.

This inverse needs no starting W or preliminary total N. The algebra in the inverse remains external. There is a difference between supplying a useful output and having the particles calculate that inverse.

## The exact search class

Each sample is a nonempty finite sum of products LXR, with L,R individual basis types, including the unit. Choices cost w(L)w(R) times W per summand. The only signal is I removal. A sample either also permits local BB or it does not. For a BB sample require the initial B count to be even on **all** inputs. Require an integer multiple kN of signals in total and four linearly independent terminal weights.

The search coalesces rows with identical preparation cost, identity signal and final weight, ignoring rearrangements of the four locations. At budget nine there are 16 successful distinct row sets. At every smaller budget there are none. A budget S permits at most S−3 in any one location. Every allowed sum is included by enumerating multisets of summands up to that bound.

## A short proof of the minimum

Let S be the combined cost factor, D the part spent in locations allowing BB. On H=I+A+B+C every basis product LHR is w(L)w(R) times H. Thus at input H the identity count gives

    4k = S + D/2.

Every BB location has even cost by testing B parity on H. Without BB, all identity counts are insensitive to the B,C split, because ordinary products preserve the three arithmetic readings which fix the I count. There must be at least two split-sensitive locations, since the combined identity total kN has no split sensitivity. Hence D≥4.

Below nine, with S≥4 and D even, only (S,D,k)=(6,4,2) and (8,8,3) remain. At six there must be two BB samples of cost two and two ordinary samples of cost one. At eight all four must be BB samples of cost two.

A single cost-two basis product has an odd B count on some input. A cost-two BB location must therefore use two cost-one products. Those products permute I,A and B,C separately. Their B counts must be the same to give even parity. Such a location makes either b or c identities on inputs supported on B,C. An ordinary cost-one location makes none there. Testing X=B+C gives only two or four identities respectively, while the proposed totals require four or six. This rules out both cases.

The lower bound is specific to the stated sample class. Other reactions, extra measurements, different target totals and prearranged control particles may change it. Starting weight is distinct from input copies, gate work and elapsed time.
