# The price of a small imbalance

Experimental · [Direct reader](SHEAR_READERS.md) · [Construction](lobe_imbalance.py) · [Exact feasibility](imbalance_check.py)

**A blank split 51/49 can look perfect on a finite test even though no direct reader with polynomial growth works on the whole line.** Covering another hundred lobe spacings exactly multiplies the necessary local response discrepancy by about 54.6. This is a limitation of direct recovery by one fixed mean. [Reading several moments together](ROLE_LIMIT.md) avoids it.

## Count the response that cancels inside the packet

Use horizontal offsets −q and p with weights p>1/2 and q=1−p>0. The separation is one, and the mean is zero. Let the original vertical coordinate Y be independent, centered and bounded. Write s=a−q for the left coordinate after the shift. Test |b|≤B with B>0.

For any continuous reader F define its normalized response discrepancy on one lobe by

    h(t) = mean over Y of [F(t,Y+Bt)−F(t,Y−Bt)]/(2B) − 1.

The value h(0)=−1 is forced because both tests at zero are identical. A reader whose worst absolute error is E must satisfy

    |p h(s)+q h(s+1)| ≤ E/B.

This budget concerns the *difference* of two readings on one lobe, normalized by 2B. It is not a bound on all amplitudes, energies or precision costs in an apparatus.

## A sharp range and error tradeoff

Take an integer N≥1. Test every s from −N to N−1. Limit |h| to C≥1 on [−N,N]. With R=p/q the least possible worst-case error is

    E = B(p−q) max(0, (Rᴺ−C)/(Rᴺ−1)).

Indeed, |h(j+1)| ≥ R |h(j)| − E/(Bq). Starting from |h(0)|=1, iterating N times forces C ≥ Rᴺ − E(Rᴺ−1)/(B(p−q)). Exact recovery needs C≥Rᴺ even though the average is bounded by B. This lower bound uses only the integer test points and two values of b.

To attain it let η=max(0,(Rᴺ−C)/(Rᴺ−1)) and set

    H(t) = −cos(πt) [η+(1−η)R^min(t,N)],
    F(t,v) = v (1+H(t))/t.

At zero use the continuous limit −v(1−η) log R. This choice gives h=H. The two exponential terms cancel because qR=p and the cosine changes sign. The residual is −b(p−q)η cos(πs). Its maximum equals the bound and |H|≤C. Capping the exponent outside the window makes this a continuous reader of polynomial growth. The corner at N is allowed in this observation problem.

On the whole line a fixed reader of polynomial growth has |h(N)| growing at most polynomially. Taking N to infinity gives E≥B(p−q). Setting η=1 attains this without any growing term. This quantifies the loss of the [Fourier zero](SHEAR_READERS.md) since |p+q exp(ik)|≥p−q. If exponential growth is allowed, the uncapped exponential with η=0 works algebraically for all translations.

## Examples and independent checks

| Left mass | N | Least C for exact recovery | Least error at C=2, B=7 |
| ---: | ---: | ---: | ---: |
| 0.51 | 100 | 54.6273 | 0.13739 |
| 0.55 | 10 | 7.4388 | 0.59128 |
| 0.60 | 10 | 57.6650 | 1.37529 |
| 0.60 | 20 | 3325.2567 | 1.39958 |

The forward test evaluates 69,360 combinations. The independent exact check propagates allowable intervals backwards for 300 choices of p, N and C. It verifies feasibility at the bound and infeasibility just below each positive bound. For p=q the initial cancellation is exact with C=1. An unknown or changing mass split requires its own calibration.
