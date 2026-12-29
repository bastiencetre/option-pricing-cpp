#pragma once

#include <cstdint>

#include "pricing/option.hpp"

namespace pricing {

struct McConfig {
  int paths = 100'000;           ///< number of simulated payoffs, an even number >= 4
  std::uint64_t seed = 42;       ///< same seed, same draws
  bool antithetic = false;       ///< simulate Z and -Z, and average each pair
  bool control_variate = false;  ///< correct with a correlated quantity of known mean
};

/// Result of a simulation. The 95 % confidence interval is value +- 1.96 std_error.
struct Estimate {
  double value;
  double std_error;
};

/// European option. The spot follows a geometric Brownian motion, simulated exactly in one step.
/// Control variate: the terminal spot, whose mean is the forward.
Estimate mc_price(const Option& option, const Market& market, double vol, const McConfig& config);

/// Option on the arithmetic average of the spot at `observations` equally spaced dates, the last
/// one being the maturity. There is no closed form.
/// Control variate: the same option on the geometric average.
Estimate mc_asian_price(const Option& option, const Market& market, double vol, int observations,
                        const McConfig& config);

/// Closed-form price of the option on the geometric average, which is lognormal.
double geometric_asian_price(const Option& option, const Market& market, double vol,
                             int observations);

struct McGreeks {
  Estimate delta;
  Estimate gamma;
  Estimate vega;
};

/// Greeks of a European option without finite differences.
///
/// Delta and vega differentiate the payoff along each path. The payoff of gamma would be a Dirac
/// mass at the strike, so gamma differentiates the density of the spot instead (likelihood ratio
/// applied to the pathwise delta). The control variate option is ignored.
McGreeks mc_greeks(const Option& option, const Market& market, double vol, const McConfig& config);

}  // namespace pricing
