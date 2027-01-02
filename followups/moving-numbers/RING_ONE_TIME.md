# One late weight reading can reverse the answer

Experimental computation · [Delayed distinction](RING_LATE_MOMENTS.md) · [Verifier](ring_one_time.py) · [Control](ring_one_time_check.py)

In the seven-name delayed family, four particles suffice to distinguish the two rules from exact weight histories. Now restrict the observer to one bit. **Is there one survivor by time t?** Even the sign of the difference depends on when we look.

Use a five-site ring, unit hop rate, unit reaction rate per colocated pair, full retention and independent fair headings. Place [Y₊ Y₊][a][E] on consecutive sites. Use r = 2 and compare s = 0 and 1. The following are numerical probabilities from the finite Markov chain. The last column is the second minus the first in millionths.

| t | First | Second | Difference × 10⁶ |
| ---: | ---: | ---: | ---: |
| 1 | 0.005686 | 0.005678 | −7.35 |
| 2 | 0.039791 | 0.039777 | −14.67 |
| 4 | 0.179544 | 0.179548 | +3.97 |
| 8 | 0.498518 | 0.498530 | +12.51 |
| 16 | 0.844455 | 0.844467 | +11.63 |
| 32 | 0.985686 | 0.985689 | +2.54 |

The original early-time coefficient has the correct sign very early. It cannot predict the sign for every deadline. Switching to opposite Y labels reverses each difference. Setting retention to zero erases them.

## Computation

Only the first two mergers can affect directions before the final weight loss. Keep both Y labels in a single class. Only an initial Y pair followed by a meeting with a can transmit the difference. After that initial pair the X distribution is independent of the fresh heading. Its probability of donating against a at full retention is 5/9 for the first rule, 1/2 for the second, or 11/18 for the second with opposite Y inputs. For any other first pair, a subsequent Y product has a fresh heading independent of the Y signs. Two remaining particles need no labels.

Reduce states by translation, reflection with heading reversal, and exchange of identical particles. Run a Poisson clock of rate 10, assigning rate one to each possible hop and each colocated pair, filling unused rate with idle steps. The verifier computes integer path counts backwards from absorption and then evaluates the Poisson series numerically. The control propagates all original labels and absolute sites forwards, including the heading lottery, and checks through the seventh tick for all three choices. The model supplies these rates and labels. This is a prediction for a constructed experiment.
