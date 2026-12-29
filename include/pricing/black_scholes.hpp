#pragma once

#include "pricing/option.hpp"

namespace pricing {

/// Sensitivities of the price V, in natural units: nothing is rescaled to 1 % or to one day.
struct Greeks {
  double delta;  ///< dV/dS
  double gamma;  ///< d2V/dS2
  double vega;   ///< dV/dvol, for a volatility move of 1.00 (100 volatility points)
  double theta;  ///< dV/dt as calendar time passes, per year: the opposite of dV/dT
  double rho;    ///< dV/dr, for a rate move of 1.00
};

/// Black-Scholes-Merton price of a European option.
///
/// When vol * sqrt(maturity) is zero there is no randomness left: the price is the discounted
/// payoff on the forward, max(S exp(-qT) - K exp(-rT), 0) for a call. At maturity this is the
/// payoff itself.
///
/// Throws std::invalid_argument if an input is out of range (see src/validate.hpp).
double bs_price(const Option& option, const Market& market, double vol);

/// Closed-form sensitivities of bs_price(), with the same input checks.
///
/// When vol * sqrt(maturity) is zero, they are the sensitivities of the limit price above, with
/// zero gamma and vega. At its kink the limit price has no derivative: by convention the result is
/// then finite, with a delta between the slopes on each side.
Greeks bs_greeks(const Option& option, const Market& market, double vol);

}  // namespace pricing
