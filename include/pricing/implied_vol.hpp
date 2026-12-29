#pragma once

#include <optional>

#include "pricing/option.hpp"

namespace pricing {

struct ImpliedVol {
  double vol;
  int iterations;  ///< Newton and bisection steps used
};

/// Volatility at which bs_price() gives back `price`.
///
/// Newton's method inside a bracket, with a bisection step whenever Newton cannot be trusted.
///
/// Returns std::nullopt when the price does not determine a positive volatility: price outside the
/// no-arbitrage bounds or exactly on one of them (at the lower bound, every small enough
/// volatility gives the same rounded price), price that is not a number, or option at maturity.
/// Also when 200 steps are not enough, which only happens for prices of order 1e-100 or less.
/// Throws std::invalid_argument if the option or the market is out of range.
std::optional<ImpliedVol> implied_vol(const Option& option, const Market& market, double price);

}  // namespace pricing
