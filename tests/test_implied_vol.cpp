#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "check.hpp"
#include "pricing/black_scholes.hpp"
#include "pricing/implied_vol.hpp"
#include "reference_values.hpp"
#include "scenarios.hpp"

using check::is_true;
using check::near_abs;
using check::near_rel;
using check::test;
using pricing::bs_greeks;
using pricing::bs_price;
using pricing::implied_vol;
using pricing::Market;
using pricing::Option;
using pricing::OptionType;

namespace {

constexpr OptionType call = OptionType::call;
constexpr OptionType put = OptionType::put;

// Best accuracy that any solver can reach. A price is known up to a rounding error of about
// eps * max(S, K), and an error dp on the price moves the volatility by dp / vega.
double attainable_error(const Scenario& s) {
  const double eps = std::numeric_limits<double>::epsilon();
  const double vega = bs_greeks(s.option, s.market, s.vol).vega;
  return eps * std::max(s.market.spot, s.option.strike) / vega;
}

}  // namespace

int main() {
  test("textbook: Hull, a call quoted 1.875 has an implied volatility of 23.5 %", [] {
    const auto result = implied_vol({call, 20.0, 0.25}, {21.0, 0.10}, 1.875);
    is_true(result.has_value(), "a volatility exists");
    if (result) near_abs(result->vol, 0.235, 5e-4);
  });

  test("round trip: volatility -> price -> volatility", [] {
    int tested = 0;
    for_each_scenario([&tested](const Scenario& s) {
      // Without time value left, the price says nothing about the volatility.
      const double tolerance = 1e-12 + 50.0 * attainable_error(s);
      if (!(tolerance < 1e-6)) return;
      ++tested;
      const auto result = implied_vol(s.option, s.market, bs_price(s.option, s.market, s.vol));
      is_true(result.has_value(), describe(s) + ": no volatility found");
      if (result) near_abs(result->vol, s.vol, tolerance, describe(s));
    });
    is_true(tested >= 450, "the grid was tested: " + std::to_string(tested) + " scenarios");
  });

  test("extreme volatilities: 1 % and 300 %", [] {
    for (double vol : {0.01, 3.0}) {
      const Option option{call, 100.0, 1.0};
      const Market market{100.0, 0.0, 0.0};
      const auto result = implied_vol(option, market, bs_price(option, market, vol));
      is_true(result.has_value(), "no volatility found for " + std::to_string(vol));
      if (result) near_rel(result->vol, vol, 1e-10);
    }
  });

  test("far out of the money, where vega is nearly zero", [] {
    for (const auto& ref : price_references) {
      // Prices of order 1e-12. Below, at 1e-45, Newton only gains a factor e per step.
      if (ref.price >= 1e-6 || ref.price < 1e-20) continue;
      const auto result = implied_vol(ref.option, ref.market, ref.price);
      is_true(result.has_value(), std::string(ref.name) + ": no volatility found");
      if (result) near_rel(result->vol, ref.vol, 1e-9, ref.name);
    }
  });

  test("Newton does the work: few iterations on liquid options", [] {
    for_each_scenario([](const Scenario& s) {
      const double price = bs_price(s.option, s.market, s.vol);
      const double unit = s.market.spot * std::sqrt(s.option.maturity);
      if (bs_greeks(s.option, s.market, s.vol).vega < 0.05 * unit) return;
      const auto result = implied_vol(s.option, s.market, price);
      if (!result) return;  // reported by the round trip
      is_true(result->iterations <= 20,
              describe(s) + ": " + std::to_string(result->iterations) + " iterations");
    });
  });

  test("no volatility for a price outside the no-arbitrage bounds", [] {
    const Market market{100.0, 0.05, 0.02};
    const double spot = 100.0 * std::exp(-0.02);
    const double strike = 90.0 * std::exp(-0.05);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const Option c{call, 90.0, 1.0};
    const Option p{put, 90.0, 1.0};
    is_true(!implied_vol(c, market, spot - strike - 0.01), "call below its lower bound");
    is_true(!implied_vol(c, market, spot), "call at its upper bound");
    is_true(!implied_vol(c, market, spot + 0.01), "call above its upper bound");
    is_true(!implied_vol(p, market, 0.0), "put at its lower bound");
    is_true(!implied_vol(p, market, -0.01), "negative price");
    is_true(!implied_vol(p, market, strike + 0.01), "put above its upper bound");
    is_true(!implied_vol(p, market, nan), "price is NaN");
  });

  test("no volatility at maturity", [] {
    is_true(!implied_vol({call, 100.0, 0.0}, {110.0, 0.05}, 10.0), "price equal to the payoff");
    is_true(!implied_vol({call, 100.0, 0.0}, {110.0, 0.05}, 12.0), "price above the payoff");
  });

  return check::summary("implied_vol");
}
