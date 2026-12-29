#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "check.hpp"
#include "pricing/black_scholes.hpp"
#include "reference_values.hpp"
#include "scenarios.hpp"

using check::is_true;
using check::near_abs;
using check::near_rel;
using check::test;
using check::throws;
using pricing::bs_price;
using pricing::Market;
using pricing::Option;
using pricing::OptionType;

namespace {

constexpr OptionType call = OptionType::call;
constexpr OptionType put = OptionType::put;

double discounted_spot(const Scenario& s) {
  return s.market.spot * std::exp(-s.market.dividend * s.option.maturity);
}

double discounted_strike(const Scenario& s) {
  return s.option.strike * std::exp(-s.market.rate * s.option.maturity);
}

}  // namespace

int main() {
  test("textbook: Hull, Options, Futures, and Other Derivatives", [] {
    const Market market{.spot = 42.0, .rate = 0.10};
    near_abs(bs_price({call, 40.0, 0.5}, market, 0.20), 4.76, 0.005, "call");
    near_abs(bs_price({put, 40.0, 0.5}, market, 0.20), 0.81, 0.005, "put");
  });

  test("textbook: Haug, The Complete Guide to Option Pricing Formulas", [] {
    near_abs(bs_price({call, 65.0, 0.25}, {60.0, 0.08, 0.00}, 0.30), 2.1334, 5e-5, "stock");
    near_abs(bs_price({put, 95.0, 0.50}, {100.0, 0.10, 0.05}, 0.20), 2.4648, 5e-5, "index");
    near_abs(bs_price({put, 70.0, 0.50}, {75.0, 0.10, 0.05}, 0.35), 4.0870, 5e-5, "index 2");
    near_abs(bs_price({call, 19.0, 0.75}, {19.0, 0.10, 0.10}, 0.28), 1.7011, 5e-5, "futures call");
    near_abs(bs_price({put, 19.0, 0.75}, {19.0, 0.10, 0.10}, 0.28), 1.7011, 5e-5, "futures put");
    near_abs(bs_price({call, 1.60, 0.50}, {1.56, 0.06, 0.08}, 0.12), 0.0291, 5e-5, "currency");
  });

  test("numerical integration of the expected payoff, 12 digits", [] {
    for (const auto& ref : price_references) {
      if (ref.price < 1e-6) continue;  // next test
      near_rel(bs_price(ref.option, ref.market, ref.vol), ref.price, 1e-12, ref.name);
    }
  });

  test("far out of the money, the relative error stays small", [] {
    for (const auto& ref : price_references) {
      if (ref.price >= 1e-6) continue;
      near_rel(bs_price(ref.option, ref.market, ref.vol), ref.price, 1e-9, ref.name);
    }
  });

  test("put-call parity", [] {
    for_each_scenario([](Scenario s) {
      s.option.type = call;
      const double call_price = bs_price(s.option, s.market, s.vol);
      s.option.type = put;
      const double put_price = bs_price(s.option, s.market, s.vol);
      near_abs(call_price - put_price, discounted_spot(s) - discounted_strike(s), 1e-12,
               describe(s));
    });
  });

  test("the price lies between its no-arbitrage bounds", [] {
    for_each_scenario([](const Scenario& s) {
      const double sign = s.option.type == call ? 1.0 : -1.0;
      const double low = std::max(sign * (discounted_spot(s) - discounted_strike(s)), 0.0);
      const double high = s.option.type == call ? discounted_spot(s) : discounted_strike(s);
      const double price = bs_price(s.option, s.market, s.vol);
      is_true(price >= low - 1e-12 && price <= high, describe(s));
    });
  });

  test("the price increases with the volatility", [] {
    for_each_scenario([](const Scenario& s) {
      const double price = bs_price(s.option, s.market, s.vol);
      is_true(bs_price(s.option, s.market, 1.1 * s.vol) > price - 1e-13, describe(s));
    });
  });

  test("the price is convex in the strike: a butterfly never has a negative price", [] {
    for_each_scenario([](Scenario s) {
      const double middle = bs_price(s.option, s.market, s.vol);
      s.option.strike -= 5.0;
      const double low = bs_price(s.option, s.market, s.vol);
      s.option.strike += 10.0;
      const double high = bs_price(s.option, s.market, s.vol);
      is_true(low - 2.0 * middle + high >= -1e-12, describe(s));
    });
  });

  test("at maturity the price is the payoff", [] {
    for (double spot : {80.0, 100.0, 120.0}) {
      const Market market{spot, 0.05, 0.02};
      const std::string label = "S = " + std::to_string(spot);
      near_abs(bs_price({call, 100.0, 0.0}, market, 0.2), std::max(spot - 100.0, 0.0), 0.0, label);
      near_abs(bs_price({put, 100.0, 0.0}, market, 0.2), std::max(100.0 - spot, 0.0), 0.0, label);
    }
  });

  test("with zero volatility the price is the discounted payoff on the forward", [] {
    for_each_scenario([](Scenario s) {
      s.vol = 0.0;
      const double sign = s.option.type == call ? 1.0 : -1.0;
      const double expected = std::max(sign * (discounted_spot(s) - discounted_strike(s)), 0.0);
      near_abs(bs_price(s.option, s.market, s.vol), expected, 1e-13, describe(s));
    });
  });

  test("a tiny volatility gives nearly the same price as zero volatility", [] {
    for (double vol : {1e-6, 1e-9, 1e-15, 1e-300}) {
      for_each_scenario([vol](Scenario s) {
        const double limit = bs_price(s.option, s.market, 0.0);
        s.vol = vol;
        near_abs(bs_price(s.option, s.market, vol), limit, 1e-12 + 100.0 * vol, describe(s));
      });
    }
  });

  test("a huge volatility gives the upper no-arbitrage bound", [] {
    const Market market{100.0, 0.05, 0.03};
    near_rel(bs_price({call, 120.0, 1.0}, market, 50.0), 100.0 * std::exp(-0.03), 1e-14, "call");
    near_rel(bs_price({put, 120.0, 1.0}, market, 50.0), 120.0 * std::exp(-0.05), 1e-14, "put");
  });

  test("invalid inputs are rejected", [] {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const Option option{call, 100.0, 1.0};
    const Market market{100.0, 0.05};
    using Error = std::invalid_argument;
    throws<Error>([&] { bs_price({call, -1.0, 1.0}, market, 0.2); }, "negative strike");
    throws<Error>([&] { bs_price({call, 100.0, -1.0}, market, 0.2); }, "negative maturity");
    throws<Error>([&] { bs_price(option, {0.0, 0.05}, 0.2); }, "zero spot");
    throws<Error>([&] { bs_price(option, {100.0, nan}, 0.2); }, "rate is NaN");
    throws<Error>([&] { bs_price(option, market, -0.2); }, "negative volatility");
    throws<Error>([&] { bs_price(option, market, nan); }, "volatility is NaN");
  });

  return check::summary("price");
}
