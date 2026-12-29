#include "pricing/implied_vol.hpp"

#include <algorithm>
#include <cmath>

#include "pricing/black_scholes.hpp"
#include "validate.hpp"

namespace pricing {

namespace {

// Relative size of the last step. The price is only known up to rounding, so asking for a zero
// step would make the iteration wander in the noise.
constexpr double tolerance = 1e-12;
constexpr int max_iterations = 200;

// The price is convex in the volatility below this point and concave above. Started here, Newton's
// method converges without ever crossing the solution (Manaster and Koehler, 1982).
double inflexion_point(const Option& option, const Market& market) {
  const double log_moneyness =
      std::log(market.spot / option.strike) + (market.rate - market.dividend) * option.maturity;
  return std::sqrt(2.0 * std::abs(log_moneyness) / option.maturity);
}

}  // namespace

std::optional<ImpliedVol> implied_vol(const Option& option, const Market& market, double price) {
  validate(option, market);
  if (option.maturity == 0.0) return std::nullopt;

  const double spot_pv = market.spot * std::exp(-market.dividend * option.maturity);
  const double strike_pv = option.strike * std::exp(-market.rate * option.maturity);
  const bool is_call = option.type == OptionType::call;
  const double lower_bound = std::max(is_call ? spot_pv - strike_pv : strike_pv - spot_pv, 0.0);
  const double upper_bound = is_call ? spot_pv : strike_pv;
  // Written so that a NaN price is rejected.
  if (!(price > lower_bound && price < upper_bound)) return std::nullopt;

  // Bracket [low, high] of the solution. The price tends to upper_bound, so the loop ends.
  double low = 0.0;
  double high = 1.0;
  while (bs_price(option, market, high) < price) {
    low = high;
    high *= 2.0;
  }

  double vol = inflexion_point(option, market);
  // At the money forward the inflexion point is 0, where vega gives no information.
  if (!(vol > low && vol < high)) vol = 0.5 * (low + high);

  for (int iteration = 1; iteration <= max_iterations; ++iteration) {
    const double error = bs_price(option, market, vol) - price;
    (error > 0.0 ? high : low) = vol;

    const double newton = vol - error / bs_greeks(option, market, vol).vega;
    // Convergence is tested before the bracket: once converged, the Newton point falls on an end
    // of the bracket, and a bisection step would throw the solution away.
    if (std::abs(newton - vol) <= tolerance * vol) return ImpliedVol{newton, iteration};

    // Newton is not trusted when it leaves the bracket. This also covers a zero vega, for which
    // the step is infinite or NaN.
    const bool inside = newton > low && newton < high;
    vol = inside ? newton : 0.5 * (low + high);
    if (high - low <= tolerance * high) return ImpliedVol{vol, iteration};
  }
  return std::nullopt;
}

}  // namespace pricing
