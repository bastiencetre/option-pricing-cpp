| computation | NumPy | C++ | ratio |
|---|---|---|---|
| Black-Scholes, 1M options | 19.3 ms | 28.5 ms | 0.7x |
| European Monte Carlo, 1M paths | 7.8 ms | 15.8 ms | 0.5x |
| Asian Monte Carlo, 200k paths x 12 dates | 15.3 ms | 27.3 ms | 0.6x |
| Delta hedging, 20k paths x 63 dates | 22.0 ms | 48.2 ms | 0.5x |
| American put, 1000 x 1000 grid | 162.9 ms | 6.0 ms | 27.3x |
