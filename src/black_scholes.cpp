#include "pricing/black_scholes.hpp"

#include <cmath>
#include <limits>

#include "pricing/normal.hpp"
#include "validate.hpp"

namespace pricing {

namespace {

// Quantities shared by the price and the greeks.
struct Terms {
  double sign;       // +1 for a call, -1 for a put
  double spot_pv;    // S exp(-qT)
  double strike_pv;  // K exp(-rT)
  double stdev;      // vol sqrt(T)
  double d1;
  double d2;
};

Terms compute_terms(const Option& option, const Market& market, double vol) {
  Terms t{};
  t.sign = option.type == OptionType::call ? 1.0 : -1.0;
  t.spot_pv = market.spot * std::exp(-market.dividend * option.maturity);
  t.strike_pv = option.strike * std::exp(-market.rate * option.maturity);
  t.stdev = vol * std::sqrt(option.maturity);

  if (t.stdev > 0.0) {
    const double drift = (market.rate - market.dividend + 0.5 * vol * vol) * option.maturity;
    t.d1 = (std::log(market.spot / option.strike) + drift) / t.stdev;
    t.d2 = t.d1 - t.stdev;
  } else {
    // No randomness: d1 and d2 tend to +-infinity, or to 0 when the forward equals the strike.
    // Dividing by stdev would give 0 / 0 in that last case.
    const double infinity = std::numeric_limits<double>::infinity();
    const double moneyness = t.spot_pv - t.strike_pv;
    t.d1 = moneyness > 0.0 ? infinity : moneyness < 0.0 ? -infinity : 0.0;
    t.d2 = t.d1;
  }
  return t;
}

}  // namespace

// For a put, N(-d) is evaluated directly: neither 1 - N(d) nor put-call parity keeps the relative
// accuracy of a price far out of the money.
double bs_price(const Option& option, const Market& market, double vol) {
  validate(option, market, vol);
  const Terms t = compute_terms(option, market, vol);
  return t.sign * (t.spot_pv * norm_cdf(t.sign * t.d1) - t.strike_pv * norm_cdf(t.sign * t.d2));
}

Greeks bs_greeks(const Option& option, const Market& market, double vol) {
  validate(option, market, vol);
  const Terms t = compute_terms(option, market, vol);
  const double n1 = norm_cdf(t.sign * t.d1);
  const double n2 = norm_cdf(t.sign * t.d2);

  Greeks g{};
  g.delta = t.sign * t.spot_pv / market.spot * n1;
  g.rho = t.sign * option.maturity * t.strike_pv * n2;
  g.theta = t.sign * (market.dividend * t.spot_pv * n1 - market.rate * t.strike_pv * n2);

  // The terms below come from the randomness of the spot and vanish with it.
  if (t.stdev > 0.0) {
    const double density = t.spot_pv * norm_pdf(t.d1);
    const double root_maturity = std::sqrt(option.maturity);
    g.gamma = density / (market.spot * market.spot * t.stdev);
    g.vega = density * root_maturity;
    g.theta -= density * vol / (2.0 * root_maturity);
  }
  return g;
}

}  // namespace pricing
