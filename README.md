# Market Risk VaR

**Scenario Vectors and the Quantile, in q/KDB+**

*The Risk Trilogy: Day, Life & Order in q/KDB+*. I. Day: this paper. II. Life: [Counterparty Risk and xVA](https://rohanshiloh.github.io/xva-ccr/xVA.html). III. Order: [Pre-Trade Risk](https://rohanshiloh.github.io/Pre-Trade-Risk/).

[Read the paper](https://rohanshiloh.github.io/var-agg/)

VaR is a quantile, and quantiles do not add. What adds is the *strip*: one position's P&L under each of the 500 days of the scenario window. Keep the strips, sum them along any hierarchy a user may see, and take the quantile last.

The paper builds a market risk VaR platform in pure q:

- **Three models, chosen per desk:** full revaluation, sensitivities (delta, gamma, vega, DV01, CS01), and corporate credit on issuer spreads
- **One contract:** strips from different scenario sets carry different axes and are refused, not added
- **Entitlements:** a filter on strips before the sum, and dynamic filtering: any slice asked at run time
- **Allocation and explain:** Euler, smoothed Euler, incremental VaR, day-over-day explain
- **Operations:** shape, missing, stale, duplicate and reconciliation checks, and position movers
- **Breaches:** limit breaches, backtesting exceptions (traffic light, Kupiec, Christoffersen) and P&L attribution (Spearman, KS), with one evidence pack, plus filtered historical simulation and a GPD tail fit
- **Stress:** hypothetical scenarios, a historical replay and a reverse stress test
- **Sample portfolios:** a client book before it moves in: margin with a liquidity add-on, stress against margin, the desk as principal

## Files

| File | What it is |
|---|---|
| `index.html` | The paper |
| `var.q` | The platform: `.var`, `.bt`, `.st`, `.ops` |
| `dump.q` | 85 tests, PASS or FAIL |
| `mirror.py` | `var.q` in NumPy, line for line: every figure in the paper |
| `var_check.py` | q against NumPy, SciPy, QuantLib and the mirror, through PyKX |

## Run

```
cd ~/Code/var-agg
q dump.q                     # 85 tests pass in KDB-X 5.0
pip install pykx numpy scipy QuantLib
python3 var_check.py         # q against Python
```

Requires kdb+ 4.0 or later, or KDB-X. `var_check.py` needs a licensed PyKX.
