#include "pricing/hedging.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "pricing/black_scholes.hpp"
#include "pricing/random.hpp"
#include "validate.hpp"

namespace pricing {

std::vector<double> hedge_pnl(const Option& option, const Market& market,
                              const HedgeConfig& config) {
  validate(option, market, config.implied_vol);
  validate(option, market, config.hedge_vol);
  validate(option, market, config.realized_vol);
  require(option.maturity > 0.0, "maturity must be positive");
  require(std::isfinite(config.drift), "drift must be finite");
  require(config.cost >= 0.0 && config.cost < 1.0, "cost must be a fraction between 0 and 1");
  require(config.rebalancings >= 1, "at least one hedging date is needed");
  require(config.paths >= 1, "at least one path is needed");

  const double dt = option.maturity / config.rebalancings;
  const double vol = config.realized_vol;
  const double log_drift = (config.drift - market.dividend - 0.5 * vol * vol) * dt;
  const double stdev = vol * std::sqrt(dt);
  const double interest = std::exp(market.rate * dt);
  const double dividend = std::expm1(market.dividend * dt);  // paid per unit of stock held
  const double premium = bs_price(option, market, config.implied_vol);

  NormalGenerator normal(config.seed);
  std::vector<double> pnl(static_cast<std::size_t>(config.paths));
  for (double& result : pnl) {
    double spot = market.spot;
    double cash = premium;
    double shares = 0.0;

    // Buys (or sells) what is missing to hold `target` shares. The cost is always paid.
    const auto trade = [&](double target) {
      const double amount = (target - shares) * spot;
      cash -= amount + config.cost * std::abs(amount);
      shares = target;
    };

    for (int i = 0; i < config.rebalancings; ++i) {
      const Option remaining{option.type, option.strike, option.maturity - i * dt};
      trade(bs_greeks(remaining, {spot, market.rate, market.dividend}, config.hedge_vol).delta);
      spot *= std::exp(log_drift + stdev * normal());
      cash = cash * interest + shares * spot * dividend;
    }

    trade(0.0);
    const double intrinsic =
        option.type == OptionType::call ? spot - option.strike : option.strike - spot;
    cash -= std::max(intrinsic, 0.0);
    result = cash * std::exp(-market.rate * option.maturity);
  }
  return pnl;
}

PnlSummary summarize(std::vector<double> pnl) {
  require(pnl.size() >= 20, "at least 20 values are needed");
  const double n = static_cast<double>(pnl.size());
  double mean = 0.0;
  for (double x : pnl) mean += x / n;
  double sum_of_squares = 0.0;
  for (double x : pnl) sum_of_squares += (x - mean) * (x - mean);
  const double std_dev = std::sqrt(sum_of_squares / (n - 1.0));

  // The worst 5 % of the values come first, in any order.
  const std::size_t tail = pnl.size() / 20;
  const auto quantile = pnl.begin() + static_cast<std::ptrdiff_t>(tail);
  std::nth_element(pnl.begin(), quantile, pnl.end());
  double shortfall = 0.0;
  for (auto it = pnl.begin(); it != quantile; ++it) shortfall += *it / static_cast<double>(tail);
  return {mean, std_dev, std_dev / std::sqrt(n), *quantile, shortfall};
}

}  // namespace pricing
