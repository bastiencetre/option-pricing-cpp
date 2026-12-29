# Option Pricing in C++

**A C++20 option pricing library callable from Python: Black-Scholes, Monte Carlo, finite
differences, and what happens when the option is actually hedged.**

![Delta hedging of a sold call](figures/hedging.png)

| Component | Measured result |
|---|---|
| Black-Scholes prices and greeks | 11 to 12 correct digits against numerical integration, still 9 for prices of order 1e-45 |
| Monte Carlo | error in 1/√N; a geometric control variate divides the variance of an Asian option by **1,300** |
| Finite differences | Crank-Nicolson of order **2.00** once the kink of the payoff is smoothed, 1.09 otherwise |
| American options | within 4e-4 of extrapolated binomial trees |
| Delta hedging | risk within 2 % of theory at 252 dates; with costs, there is a best hedging frequency |
| C++ against NumPy | **27 times faster** on the American put, slower where NumPy vectorises |

## Quick start

A C++20 compiler and `make` are enough for the library and its 70 tests.

```bash
make test             # every C++ test suite
make sanitize         # same tests under the address and undefined-behaviour sanitizers

pip install -r requirements.txt
make test-python      # builds the Python module and tests it against SciPy
make studies          # recomputes every number and figure below
```

```cpp
const Option option{.type = OptionType::put, .strike = 40.0, .maturity = 1.0};
const Market market{.spot = 36.0, .rate = 0.06};

bs_price(option, market, 0.20);                          // 3.8443, European
fd_price(option, market, 0.20, Exercise::american, {});  // 4.486, American
implied_vol(option, market, 3.8443);                     // std::optional, volatility 0.200
```

```python
import option_pricing as op      # PYTHONPATH=build/python

op.price("call", spot, 100, 0.5, rate=0.03, vol=0.2)     # spot can be an array
op.hedge_pnl("call", 100, 100, 0.25, 0.02, implied_vol=0.20, hedge_vol=0.20, realized_vol=0.25,
             cost=0.0005, rebalancings=63)
```

The volatility is always a separate argument, because it is the only input that cannot be observed.
The continuous dividend yield also covers currency options (foreign rate) and options on futures
(`dividend = rate`).

## 1. Black-Scholes and implied volatility

* **Tails.** `N(x)` goes through `erfc`: with `(1 + erf) / 2`, `N(-10)` comes out as 0 instead of
  7.6e-24. Puts use `N(-d)` directly, because `1 - N(d)` and put-call parity both lose digits.
* **Implied volatility.** Newton's method inside a bracket, with bisection as a fallback. It starts
  at `sqrt(2 |ln(F/K)| / T)`, the point where the price changes from convex to concave in the
  volatility: from there Newton converges without crossing the solution (Manaster and Koehler).
* **Stopping rule.** On the volatility, not on the price: far out of the money, any low volatility
  gives a price error below 1e-8.

## 2. Monte Carlo

![Monte Carlo convergence](figures/monte_carlo.png)

| option | method | price, 1M payoffs | standard error | variance divided by |
|---|---|---|---|---|
| European call (exact: 10.45058) | independent draws | 10.44806 | 0.01472 | 1.0 |
| | antithetic draws | 10.45318 | 0.01041 | 2.0 |
| | control: terminal spot | 10.45530 | 0.00561 | 6.9 |
| Asian call (reference: 6.15604) | independent draws | 6.16419 | 0.00852 | 1.0 |
| | antithetic draws | 6.15933 | 0.00591 | 2.1 |
| | control: geometric average | 6.15570 | 0.00024 | **1,300** |

* **The comparison is fair:** every method simulates the same number of payoffs, and the error of
  antithetic draws is computed on the averages of the pairs, which are the independent samples.
* **Reproducible draws.** `std::normal_distribution` gives different numbers with libstdc++ and
  libc++. The uniform numbers of `std::mt19937_64`, which the standard fixes, are converted here
  with the Box-Muller transform.
* **Greeks.** Pathwise derivatives for delta and vega. The pathwise gamma would be zero almost
  everywhere, so gamma differentiates the density instead.
* The Asian reference comes from a recursion on densities, without simulation
  (`scripts/asian_reference.py`).

## 3. Finite differences

![Order of the schemes and effect of the kink](figures/finite_differences.png)

The Black-Scholes equation is solved in `ln S`, where its coefficients are constant.

| scheme (10 space steps per time step) | price error, 800 steps | order | gamma error, 800 steps | order |
|---|---|---|---|---|
| implicit Euler | 1.3e-02 | 1.01 | 9.7e-05 | 1.01 |
| Crank-Nicolson | 1.4e-03 | 1.09 | 5.9e-02 | **-1.00** |
| Crank-Nicolson, smoothed start | 3.4e-04 | **2.00** | 1.6e-06 | 2.01 |

* **The kink matters.** Crank-Nicolson barely damps the high frequencies created by the corner of
  the payoff. With large time steps its gamma oscillates, and refining the grid makes it *worse*.
  Replacing the first two steps by four implicit half steps restores order 2 (Rannacher).
* **The explicit scheme** is stable only if `dt <= dx² / vol²`: with 100 space steps, the error
  goes from 1.4e-03 at 0.94 times the limit to 1.2e+01 at 1.05 times.
* **American exercise.** The constraint "value at least equal to the payoff" is imposed inside the
  tridiagonal solver (Brennan and Schwartz), not after it.

| | S | K | T | r | q | vol | European | American | binomial tree |
|---|---|---|---|---|---|---|---|---|---|
| put | 50 | 50 | 5/12 | 10 % | 0 | 40 % | 4.0760 | 4.2841 | 4.2842 |
| put | 36 | 40 | 1 | 6 % | 0 | 20 % | 3.8443 | 4.4866 | 4.4867 |
| put | 100 | 100 | 1 | 5 % | 3 % | 25 % | 8.6277 | 8.8824 | 8.8827 |
| call | 100 | 100 | 1 | 3 % | 7 % | 30 % | 9.5416 | 10.0401 | 10.0405 |

## 4. Delta hedging with costs

A trader sells a three-month at-the-money call for 4.23 (20 % volatility) and holds delta shares.
The figure is at the top of the page; 20,000 paths:

| hedging dates | std of the P&L, no cost | theory | mean cost at 5 bp | mean loss in the worst 5 %, with cost |
|---|---|---|---|---|
| 13 (weekly) | 0.928 | 0.976 | 0.111 | 2.299 |
| 63 (daily) | 0.434 | 0.443 | 0.182 | 1.245 |
| 252 | 0.219 | 0.222 | 0.308 | **0.915** |
| 1008 | 0.110 | 0.111 | 0.558 | 1.074 |

* **Frequency.** The risk decreases like `sqrt(pi / 4) · vega · vol / sqrt(dates)` (Derman and
  Kamal), but the cost keeps growing: beyond some frequency, the bad cases get worse again.
* **Wrong volatility.** On average the seller earns about `price(implied) - price(realized)`: with
  a realized volatility of 25 %, the mean loss is 0.99.
* **Which delta?** With 252 dates and a realized volatility of 15 %, computing delta with the
  realized volatility instead of the implied one gives the same mean, 0.99, but a standard
  deviation of 0.16 instead of 0.36. The realized volatility is of course unknown in practice.

## 5. C++ against NumPy

One thread, best of several runs, Apple M6, clang 21 with `-O2`, NumPy 2.6. Both versions are
checked to give the same results.

| computation | NumPy | C++ | ratio |
|---|---|---|---|
| Black-Scholes, 1M options | 19.3 ms | 28.5 ms | 0.7x |
| European Monte Carlo, 1M paths | 7.8 ms | 15.8 ms | 0.5x |
| Asian Monte Carlo, 200k paths x 12 dates | 15.3 ms | 27.3 ms | 0.6x |
| Delta hedging, 20k paths x 63 dates | 22.0 ms | 48.2 ms | 0.5x |
| American put, 1000 x 1000 grid | 162.9 ms | 6.0 ms | **27x** |

NumPy already runs compiled loops, so scalar C++ does not beat it on element-wise work, and its
normal generator is faster than Box-Muller. The gain is large where each value depends on the
previous one, as in the tridiagonal solver: there NumPy has nothing to vectorise.

## How the results are checked

* **Independent references** rather than the same formula written twice: numerical integration
  with 30 digits for prices and greeks, a recursion on densities for the Asian option, binomial
  trees for the American options (`scripts/`), and textbook values from Hull and Haug.
* **Properties** on a grid of 540 market situations: put-call parity, no-arbitrage bounds,
  convexity in the strike, greeks against finite differences, Black-Scholes equation.
* **Statistics.** The reported standard error is compared with the dispersion of 400 runs.
* **Accounting.** A deep in-the-money call is replicated to 1e-11 on every path, which checks
  the interest and the dividends.

## Limits

Constant volatility and rates: no smile, no jumps, no term structure. One underlying. The hedging
cost is proportional to the amount traded, without market impact.

## Repository layout

```
include/pricing/   # public headers
src/               # implementation
python/            # Python module (pybind11)
tests/             # one C++ program per suite, and tests/python
studies/           # measurements and figures of this page, tables in results/
scripts/           # reference values, computed by other methods
```

## References

* J. Hull, *Options, Futures, and Other Derivatives*.
* E. G. Haug, *The Complete Guide to Option Pricing Formulas*.
* S. Manaster and G. Koehler, *The Calculation of Implied Variances from the Black-Scholes Model*, 1982.
* M. Brennan and E. Schwartz, *The Valuation of American Put Options*, 1977.
* R. Rannacher, *Finite Element Solution of Diffusion Problems with Irregular Data*, 1984.
* E. Derman and M. Kamal, *When You Cannot Hedge Continuously: The Corrections of Black-Scholes*, 1999.

## License

MIT, see [LICENSE](LICENSE).
