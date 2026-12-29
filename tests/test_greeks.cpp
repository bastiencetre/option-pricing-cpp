#include <cmath>
#include <string>
#include <utility>

#include "check.hpp"
#include "pricing/black_scholes.hpp"
#include "reference_values.hpp"
#include "scenarios.hpp"

using check::is_true;
using check::near_abs;
using check::near_rel;
using check::test;
using pricing::bs_greeks;
using pricing::bs_price;
using pricing::Greeks;
using pricing::Market;
using pricing::OptionType;

namespace {

constexpr OptionType call = OptionType::call;
constexpr OptionType put = OptionType::put;

// Central differences. The truncation error grows like h^2 and the rounding error like eps / h
// (eps / h^2 for the second derivative), so the step must be neither too large nor too small.
template <typename F>
double derivative(F f, double x, double h) {
  return (f(x + h) - f(x - h)) / (2.0 * h);
}

template <typename F>
double second_derivative(F f, double x, double h) {
  return (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h);
}

// Order of magnitude of the move of the spot before maturity: the natural unit for a step in S.
double typical_move(const Scenario& s) {
  return s.market.spot * s.vol * std::sqrt(s.option.maturity);
}

Greeks greeks(const Scenario& s) { return bs_greeks(s.option, s.market, s.vol); }

// Left-hand side of the Black-Scholes equation, which every price must satisfy:
// theta + vol^2 S^2 gamma / 2 + (r - q) S delta - r V = 0
double equation_residual(const Scenario& s) {
  const Greeks g = greeks(s);
  const double spot = s.market.spot;
  return g.theta + 0.5 * s.vol * s.vol * spot * spot * g.gamma +
         (s.market.rate - s.market.dividend) * spot * g.delta -
         s.market.rate * bs_price(s.option, s.market, s.vol);
}

}  // namespace

int main() {
  test("textbook: Haug, The Complete Guide to Option Pricing Formulas", [] {
    const Market futures{105.0, 0.10, 0.10};
    near_abs(bs_greeks({call, 100.0, 0.5}, futures, 0.36).delta, 0.5946, 5e-5, "delta, call");
    near_abs(bs_greeks({put, 100.0, 0.5}, futures, 0.36).delta, -0.3566, 5e-5, "delta, put");
    const Market stock{55.0, 0.10};
    near_abs(bs_greeks({call, 60.0, 0.75}, stock, 0.30).gamma, 0.0278, 5e-5, "gamma");
    near_abs(bs_greeks({call, 60.0, 0.75}, stock, 0.30).vega, 18.9358, 5e-5, "vega");
    near_abs(bs_greeks({put, 405.0, 1.0 / 12.0}, {430.0, 0.07, 0.05}, 0.20).theta, -31.1924, 5e-5,
             "theta");
    near_abs(bs_greeks({call, 75.0, 1.0}, {72.0, 0.09}, 0.19).rho, 38.7325, 5e-5, "rho");
  });

  test("delta against finite differences", [] {
    for_each_scenario([](const Scenario& s) {
      const auto price = [&s](double spot) {
        return bs_price(s.option, {spot, s.market.rate, s.market.dividend}, s.vol);
      };
      const double expected = derivative(price, s.market.spot, 1e-4 * typical_move(s));
      near_abs(greeks(s).delta, expected, 1e-7, describe(s));
    });
  });

  test("gamma against finite differences", [] {
    for_each_scenario([](const Scenario& s) {
      const auto price = [&s](double spot) {
        return bs_price(s.option, {spot, s.market.rate, s.market.dividend}, s.vol);
      };
      const double unit = typical_move(s);
      const double expected = second_derivative(price, s.market.spot, 1e-3 * unit);
      near_abs(greeks(s).gamma * unit, expected * unit, 1e-5, describe(s));
    });
  });

  test("vega against finite differences", [] {
    for_each_scenario([](const Scenario& s) {
      const auto price = [&s](double vol) { return bs_price(s.option, s.market, vol); };
      const double expected = derivative(price, s.vol, 1e-4 * s.vol);
      near_abs(greeks(s).vega, expected, 1e-5, describe(s));
    });
  });

  test("theta against finite differences", [] {
    for_each_scenario([](const Scenario& s) {
      const auto price = [&s](double maturity) {
        return bs_price({s.option.type, s.option.strike, maturity}, s.market, s.vol);
      };
      const double maturity = s.option.maturity;
      near_abs(greeks(s).theta, -derivative(price, maturity, 1e-4 * maturity), 1e-5, describe(s));
    });
  });

  test("rho against finite differences", [] {
    for_each_scenario([](const Scenario& s) {
      const auto price = [&s](double rate) {
        return bs_price(s.option, {s.market.spot, rate, s.market.dividend}, s.vol);
      };
      near_abs(greeks(s).rho, derivative(price, s.market.rate, 1e-5), 1e-5, describe(s));
    });
  });

  test("derivatives of the expected payoff, computed by numerical integration", [] {
    for (const auto& ref : price_references) {
      const Greeks g = bs_greeks(ref.option, ref.market, ref.vol);
      const double tolerance = ref.price < 1e-6 ? 1e-9 : 1e-11;
      near_rel(g.delta, ref.greeks.delta, tolerance, std::string(ref.name) + ", delta");
      near_rel(g.gamma, ref.greeks.gamma, tolerance, std::string(ref.name) + ", gamma");
      near_rel(g.vega, ref.greeks.vega, tolerance, std::string(ref.name) + ", vega");
      near_rel(g.theta, ref.greeks.theta, tolerance, std::string(ref.name) + ", theta");
      near_rel(g.rho, ref.greeks.rho, tolerance, std::string(ref.name) + ", rho");
    }
  });

  test("the Black-Scholes equation holds", [] {
    for_each_scenario(
        [](const Scenario& s) { near_abs(equation_residual(s), 0.0, 1e-11, describe(s)); });
  });

  test("a call and a put have the same gamma and the same vega", [] {
    for_each_scenario([](Scenario s) {
      s.option.type = call;
      const Greeks c = greeks(s);
      s.option.type = put;
      const Greeks p = greeks(s);
      near_abs(c.gamma, p.gamma, 1e-15, describe(s) + ", gamma");
      near_abs(c.vega, p.vega, 1e-12, describe(s) + ", vega");
    });
  });

  test("no randomness left (maturity or volatility zero): slope of the limit price", [] {
    for (const auto& [maturity, vol] : {std::pair{0.0, 0.2}, std::pair{1.0, 0.0}}) {
      for (double spot : {50.0, 200.0}) {
        for (OptionType type : {call, put}) {
          const Scenario s{{type, 100.0, maturity}, {spot, 0.05, 0.02}, vol};
          const bool exercised = (type == call) == (spot > 100.0);
          const double slope = type == call ? 1.0 : -1.0;
          const double expected = exercised ? slope * std::exp(-0.02 * maturity) : 0.0;
          const Greeks g = greeks(s);
          near_abs(g.delta, expected, 1e-15, describe(s) + ", delta");
          near_abs(g.gamma, 0.0, 0.0, describe(s) + ", gamma");
          near_abs(g.vega, 0.0, 0.0, describe(s) + ", vega");
          near_abs(equation_residual(s), 0.0, 1e-13, describe(s) + ", Black-Scholes equation");
          if (!exercised) near_abs(g.rho, 0.0, 0.0, describe(s) + ", rho");
        }
      }
    }
  });

  test("no NaN at the kink: spot equal to strike, nothing random", [] {
    for (const auto& [maturity, vol] : {std::pair{0.0, 0.2}, std::pair{1.0, 0.0}}) {
      for (OptionType type : {call, put}) {
        const Scenario s{{type, 100.0, maturity}, {100.0, 0.0, 0.0}, vol};
        const Greeks g = greeks(s);
        const double slope = type == call ? g.delta : -g.delta;
        is_true(slope >= 0.0 && slope <= 1.0, describe(s) + ", delta");
        is_true(std::isfinite(g.gamma) && std::isfinite(g.vega) && std::isfinite(g.theta) &&
                    std::isfinite(g.rho),
                describe(s) + ", finite greeks");
      }
    }
  });

  return check::summary("greeks");
}
