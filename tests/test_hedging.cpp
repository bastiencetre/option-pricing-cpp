#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "pricing/black_scholes.hpp"
#include "pricing/hedging.hpp"

using check::is_true;
using check::near_abs;
using check::near_rel;
using check::test;
using check::throws;
using pricing::bs_greeks;
using pricing::bs_price;
using pricing::hedge_pnl;
using pricing::HedgeConfig;
using pricing::Market;
using pricing::Option;
using pricing::OptionType;
using pricing::PnlSummary;
using pricing::summarize;

namespace {

const Option option{OptionType::call, 100.0, 0.25};
const Market market{.spot = 100.0, .rate = 0.02, .dividend = 0.01};

// Every volatility at 20 %, no cost, a spot that grows faster than the risk-free rate.
const HedgeConfig base{.implied_vol = 0.2,
                       .hedge_vol = 0.2,
                       .realized_vol = 0.2,
                       .drift = 0.08,
                       .cost = 0.0,
                       .rebalancings = 63,
                       .paths = 20'000};

PnlSummary run(const HedgeConfig& config) { return summarize(hedge_pnl(option, market, config)); }

}  // namespace

int main() {
  test("the accounts balance: a call that behaves like a forward is replicated exactly", [] {
    // Strike far below the spot, hedged with zero volatility: delta is exp(-q (T - t)), and the
    // dividends pay exactly for the shares to buy. The result is 0 on every path, whatever the
    // spot does. A mistake in the interest, the dividends or the discounting shows here.
    const HedgeConfig config{.implied_vol = 0.0,
                             .hedge_vol = 0.0,
                             .realized_vol = 0.3,
                             .drift = 0.1,
                             .rebalancings = 7,
                             .paths = 200};
    for (double pnl : hedge_pnl({OptionType::call, 10.0, 0.5}, {100.0, 0.05, 0.04}, config)) {
      near_abs(pnl, 0.0, 1e-11);
    }
  });

  test("with a risk-neutral drift, the mean P&L is the difference of the two prices", [] {
    // The gains of the hedge then have zero mean, for any delta and any number of dates. The high
    // rate and dividend yield make a missing discount or a missing dividend visible.
    const Option one_year{OptionType::call, 100.0, 1.0};
    const Market high_rates{.spot = 100.0, .rate = 0.20, .dividend = 0.15};
    const double expected =
        bs_price(one_year, high_rates, 0.4) - bs_price(one_year, high_rates, 0.2);
    for (int rebalancings : {4, 63}) {
      const HedgeConfig config{.implied_vol = 0.4,
                               .hedge_vol = 0.3,
                               .realized_vol = 0.2,
                               .drift = high_rates.rate,
                               .rebalancings = rebalancings,
                               .paths = 40'000};
      const PnlSummary s = summarize(hedge_pnl(one_year, high_rates, config));
      near_abs(s.mean, expected, 4.0 * s.std_error, std::to_string(rebalancings) + " dates");
    }
  });

  test("the hedging error follows the theory: sqrt(pi / 4) vega vol / sqrt(dates)", [] {
    // Asymptotic result for an at-the-money option (Derman and Kamal, 1999).
    HedgeConfig config = base;
    config.rebalancings = 252;
    const double vega = bs_greeks(option, market, 0.2).vega;
    const double theory = std::sqrt(std::numbers::pi / 4.0) * vega * 0.2 / std::sqrt(252.0);
    near_rel(run(config).std_dev, theory, 0.04);
  });

  test("four times more dates halve the hedging error", [] {
    HedgeConfig often = base;
    often.rebalancings = 4 * base.rebalancings;
    near_rel(run(base).std_dev / run(often).std_dev, 2.0, 0.05);
  });

  test("hedged with the realized volatility, the profit no longer depends on the path", [] {
    HedgeConfig config = base;
    config.implied_vol = 0.25;
    config.rebalancings = 1000;
    config.paths = 4'000;
    const double expected = bs_price(option, market, 0.25) - bs_price(option, market, 0.2);
    for (double drift : {-0.2, 0.3}) {
      config.drift = drift;
      const PnlSummary s = run(config);
      near_abs(s.mean, expected, 4.0 * s.std_error, "drift " + std::to_string(drift));
      is_true(s.std_dev < 0.15 * expected, "small dispersion, drift " + std::to_string(drift));
    }
  });

  test("hedged with the implied volatility, the profit depends on the path", [] {
    HedgeConfig config = base;
    config.implied_vol = 0.25;
    config.rebalancings = 1000;
    config.paths = 4'000;
    const double std_dev_realized = run(config).std_dev;
    config.hedge_vol = 0.25;
    is_true(run(config).std_dev > 2.0 * std_dev_realized, "larger dispersion");
    is_true(run(config).mean > 0.0, "selling volatility too high is still profitable");
  });

  test("the cost is paid on every path and is proportional to its rate", [] {
    HedgeConfig config = base;
    config.paths = 500;
    const std::vector<double> free = hedge_pnl(option, market, config);
    config.cost = 0.001;
    const std::vector<double> costly = hedge_pnl(option, market, config);
    config.cost = 0.002;
    const std::vector<double> costlier = hedge_pnl(option, market, config);
    for (std::size_t i = 0; i < free.size(); ++i) {
      is_true(costly[i] < free[i], "the cost reduces the P&L");
      near_rel(free[i] - costlier[i], 2.0 * (free[i] - costly[i]), 1e-9);
    }
  });

  test("with costs there is a best hedging frequency", [] {
    const auto hedged = [](int rebalancings) {
      HedgeConfig config = base;
      config.cost = 0.0005;
      config.rebalancings = rebalancings;
      return run(config);
    };
    // Rarely: a large risk. Too often: a large cost. The worst cases are the mildest in between.
    const PnlSummary rarely = hedged(16);
    const PnlSummary between = hedged(252);
    const PnlSummary often = hedged(2000);
    is_true(rarely.std_dev > between.std_dev, "the risk decreases");
    is_true(rarely.mean > between.mean && between.mean > often.mean, "the cost increases");
    is_true(between.expected_shortfall > rarely.expected_shortfall, "better than rarely");
    is_true(between.expected_shortfall > often.expected_shortfall, "better than too often");
  });

  test("summary of known values", [] {
    std::vector<double> values(100);
    for (std::size_t i = 0; i < 100; ++i) values[(37 * i) % 100] = static_cast<double>(i + 1);
    const PnlSummary s = summarize(values);
    near_abs(s.mean, 50.5, 1e-12, "mean");
    near_abs(s.std_dev, 29.011491975882016, 1e-12, "standard deviation");
    near_abs(s.std_error, 2.9011491975882016, 1e-12, "standard error");
    near_abs(s.quantile_05, 6.0, 0.0, "quantile");
    near_abs(s.expected_shortfall, 3.0, 1e-12, "expected shortfall");
  });

  test("invalid configurations are rejected", [] {
    using Error = std::invalid_argument;
    HedgeConfig config = base;
    config.rebalancings = 0;
    throws<Error>([&] { run(config); }, "no hedging date");
    config = base;
    config.cost = -0.01;
    throws<Error>([&] { run(config); }, "negative cost");
    throws<Error>([&] { hedge_pnl({OptionType::call, 100.0, 0.0}, market, base); }, "maturity");
    throws<Error>([] { summarize({1.0, 2.0}); }, "too few values");
  });

  return check::summary("hedging");
}
