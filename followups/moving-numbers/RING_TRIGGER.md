# One launch lets the result steer the next reaction

Experimental bound · [The light rule](RING_XOR.md) · [Motion](RING_WALK.md) · [Verifier](ring_trigger.py) · [Control](ring_trigger_events.py)

Launch a group of lights at site 64 on a ring of 256 sites. Launch two identical heavy particles at 0 and 128 at the same instant. Either common heavy type works. Every particle has hop rate one. Lights choose either direction fairly per hop. The two heavy types move in opposite directions. Give every co-located pair a contact rate of one million, with fair multiplication order. Leave all products at the contact site. There are no later interventions.

At time 387, ask whether the ordinary weight is **below four**. With 1 to 2²⁰+1 initial lights the following bounds hold independently of their order.

| Number of A lights | Probability of a positive reading |
| --- | ---: |
| Even | Less than 0.000088 |
| Odd | Greater than 0.4999 |

These are conservative bounds under the rules. They do not require simulation of a million particles. The separate event simulation checks only two lights.

## What happens to the hidden answer?

Light contacts reduce the input to one I for even parity or one A for odd parity. Either weighs one. Contact with the first heavy consumes this answer. An I preserves direction. An A reverses the heavy half the time. If that happens, the two heavies approach rapidly. Their meeting creates I,A and a heavy, still of total weight four. A further reaction lowers the weight. No observation, sorting or rewrite of the intermediate answer is needed. In either case waiting indefinitely loses the signal.

## A bound with explicit time windows

Write K=10⁶. All times below are for the proof. Only the final clock is used in the experiment.

1. **Collapse.** With j≥2 lights still together, the competing rates are K binom(j,2) for a reaction and j+2 for a hop anywhere. Until the first hop, at most the sum of (j+2)/[K binom(j,2)] over j can be lost to a hop. For M initial lights this sum is (2H(M−1)+4−4/M)/K, where H denotes harmonic numbers. The expected time to collapse or the first hop is at most 2/K by summing the mean races. Markov's inequality gives failure to finish without motion within time one below d=36/K, since H(M−1)≤1+20 log 2<15 for M>1. A singleton is already ready.
2. **Separation.** Restart after successful collapse. Until reversal the heavy gap follows the difference of two independent unit Poisson walks, initially 128. A meeting by time 387 needs a fluctuation of magnitude at least 128. For one sign use r to the power of the gap displacement, divided by exp[t(r+1/r−2)]. Independent increments make this a mean-one nonnegative martingale. Stopping at the first crossing or the deadline bounds the two-sided probability by u=2 exp[387(r+1/r−2)]/r¹²⁸ with r=1.18. This is below 0.000052. For even parity an unchanged heavy is statistically equivalent to continuing its clock. Without a heavy meeting weight cannot fall below four. This gives d+u.
3. **First approach.** Whichever direction the pair travels, one heavy trails the survivor by 64. Its relative advance has jump rates 3/2 forward and 1/2 back. In 160 units missing the first encounter costs at most v<0.0000003. For a free displacement with rates f,b, time t and required advance h, the exponential bound is exp[t(f(r−1)+b(1/r−1))]/rʰ, using r=0.72 here. An earlier light encounter with the other heavy also works. Subtract u for a premature heavy meeting. Give the light-heavy pair one time unit to react without any hop. Failure costs at most 3/K+exp(−K). For odd parity a fair order reverses the heavy with probability one half.
4. **Second approach.** After reversal the directed gap advances at rate two. In 223 units failing to traverse 256 steps costs at most w<3×10⁻²¹ by the same formula with r=0.6. One unit for the heavy reaction before either hops costs at most 2/K+exp(−K) in failure probability. Their three newborn particles have total contact rate 3K. Another unit for the visible loss before any hop costs at most 1/K+exp(−K).

The windows total 1+160+1+223+1+1=387. Continuing independent Poisson paths until a relevant event is a coupling used for bounds. It does not condition free paths on having avoided a prior reaction. Combine failures by a union bound within each phase and restart at contacts. With b=2/K²>exp(−K) the odd probability is at least

    (1−d−u−v−3/K−b)(1−w−3/K−2b)/2.

The verifier checks the tails by rational bounds on exponential series. This example trades a high reaction rate and carefully prepared positions for a simple readout. The model supplies XOR through the light table and direction changes through the heavy rule. There is no claim of a faster general parity algorithm.
