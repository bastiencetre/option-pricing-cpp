#pragma once

#include <cstdint>
#include <vector>

#include "pricing/option.hpp"

namespace pricing {

/// A trader sells one option at the price given by `implied_vol`, then holds delta shares until
/// maturity. The spot moves with `realized_vol`, which the trader does not know.
struct HedgeConfig {
  double implied_vol;    ///< volatility at which the option is sold
  double hedge_vol;      ///< volatility used to compute delta
  double realized_vol;   ///< volatility of the simulated spot
  double drift = 0.0;    ///< real-world annual growth rate of the spot, before dividends
  double cost = 0.0;     ///< transaction cost, as a fraction of the amount traded
  int rebalancings = 1;  ///< number of hedging dates, equally spaced, the first one at the sale
  int paths = 10'000;
  std::uint64_t seed = 42;
};

/// Profit and loss of the seller on each path, discounted to the date of the sale.
///
/// The cash account earns the risk-free rate, the shares pay the dividend yield, and the shares
/// left at maturity are sold on the market, with the same transaction cost.
std::vector<double> hedge_pnl(const Option& option, const Market& market,
                              const HedgeConfig& config);

struct PnlSummary {
  double mean;
  double std_dev;
  double std_error;           ///< of the mean
  double quantile_05;         ///< 5 % of the paths end below
  double expected_shortfall;  ///< mean of the paths below quantile_05
};

/// Needs at least 20 values.
PnlSummary summarize(std::vector<double> pnl);

}  // namespace pricing
