#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "check.hpp"
#include "pricing/black_scholes.hpp"
#include "pricing/finite_difference.hpp"

using check::is_true;
using check::near_abs;
using check::near_rel;
using check::test;
using check::throws;
using pricing::bs_greeks;
using pricing::bs_price;
using pricing::Exercise;
using pricing::fd_price;
using pricing::fd_solve;
using pricing::FdConfig;
using pricing::FdSolution;
using pricing::Greeks;
using pricing::Market;
using pricing::Option;
using pricing::OptionType;
using pricing::Scheme;

namespace {

const Market market{.spot = 100.0, .rate = 0.05, .dividend = 0.02};
const double vol = 0.2;
const Option atm_call{OptionType::call, 100.0, 1.0};

double european_error(const Option& option, const FdConfig& config) {
  return std::abs(fd_price(option, market, vol, Exercise::european, config) -
                  bs_price(option, market, vol));
}

double gamma_error(const FdConfig& config) {
  const FdSolution solution = fd_solve(atm_call, market, vol, Exercise::european, config);
  return std::abs(solution.gamma(100.0) - bs_greeks(atm_call, market, vol).gamma);
}

// Few time steps for the space grid: dt vol^2 / dx^2 is large, Crank-Nicolson damps badly.
FdConfig large_time_steps(int space_steps, int smoothing_steps) {
  return {.space_steps = space_steps,
          .time_steps = space_steps / 10,
          .scheme = Scheme::crank_nicolson,
          .smoothing_steps = smoothing_steps};
}

}  // namespace

int main() {
  test("European prices converge to the closed form", [] {
    for (OptionType type : {OptionType::call, OptionType::put}) {
      for (double strike : {80.0, 100.0, 125.0}) {
        const Option option{type, strike, 0.75};
        for (Scheme scheme : {Scheme::implicit_euler, Scheme::crank_nicolson}) {
          const FdConfig config{.space_steps = 800, .time_steps = 800, .scheme = scheme};
          near_abs(european_error(option, config), 0.0, 3e-3, "K = " + std::to_string(strike));
        }
      }
    }
  });

  test("delta and gamma on the whole range of spots", [] {
    const FdSolution solution = fd_solve(atm_call, market, vol, Exercise::european,
                                         {.space_steps = 800, .time_steps = 400});
    for (double spot = 60.0; spot <= 160.0; spot += 7.0) {
      const Greeks exact = bs_greeks(atm_call, {spot, market.rate, market.dividend}, vol);
      const std::string label = "S = " + std::to_string(spot);
      near_abs(solution.delta(spot), exact.delta, 2e-5, label + ", delta");
      near_abs(solution.gamma(spot), exact.gamma, 2e-6, label + ", gamma");
    }
  });

  test("the values imposed at the ends of the grid are right", [] {
    for (OptionType type : {OptionType::call, OptionType::put}) {
      const Option option{type, 100.0, 1.0};
      const FdSolution solution =
          fd_solve(option, market, vol, Exercise::european, {.space_steps = 800});
      for (double spot : {31.0, 320.0}) {  // the grid spans about 30 to 330
        near_abs(solution.price(spot), bs_price(option, {spot, market.rate, market.dividend}, vol),
                 1e-3, "S = " + std::to_string(spot));
      }
    }
  });

  test("Crank-Nicolson is of order 2, implicit Euler of order 1 in time", [] {
    // Both steps divided by 2: the error is divided by 4.
    const double coarse = european_error(atm_call, {.space_steps = 200, .time_steps = 50});
    const double fine = european_error(atm_call, {.space_steps = 400, .time_steps = 100});
    near_rel(coarse / fine, 4.0, 0.03, "Crank-Nicolson, dx / 2 and dt / 2");
    // On a very fine space grid only the time error is left.
    const auto time_error = [](Scheme scheme, int time_steps) {
      return european_error(atm_call,
                            {.space_steps = 4000, .time_steps = time_steps, .scheme = scheme});
    };
    near_rel(time_error(Scheme::implicit_euler, 10) / time_error(Scheme::implicit_euler, 20), 2.0,
             0.03, "implicit Euler, dt / 2");
    near_rel(time_error(Scheme::crank_nicolson, 10) / time_error(Scheme::crank_nicolson, 20), 4.0,
             0.05, "Crank-Nicolson, dt / 2");
  });

  test("the kink of the payoff spoils Crank-Nicolson, two implicit steps repair it", [] {
    // Without smoothing the error on gamma grows when the grid is refined.
    is_true(gamma_error(large_time_steps(800, 0)) > 1.8 * gamma_error(large_time_steps(400, 0)),
            "without smoothing, gamma diverges");
    near_rel(gamma_error(large_time_steps(400, 2)) / gamma_error(large_time_steps(800, 2)), 4.0,
             0.05, "with smoothing, order 2");
  });

  test("the explicit scheme is stable only if dt <= dx^2 / vol^2", [] {
    const Market flat{100.0, 0.02, 0.0};  // no drift in ln S: the grid spans 12 vol sqrt(T)
    const int space_steps = 100;
    const double dx = 12.0 * vol / space_steps;
    const double critical = atm_call.maturity * vol * vol / (dx * dx);  // number of time steps
    const auto error = [&](double time_steps) {
      const FdConfig config{.space_steps = space_steps,
                            .time_steps = static_cast<int>(time_steps),
                            .scheme = Scheme::explicit_euler};
      return std::abs(fd_price(atm_call, flat, vol, Exercise::european, config) -
                      bs_price(atm_call, flat, vol));
    };
    is_true(error(std::ceil(1.02 * critical)) < 0.02, "just below the limit");
    is_true(error(std::floor(0.90 * critical)) > 1.0, "just above the limit");
  });

  test("American options against binomial trees", [] {
    // References: scripts/american_reference.py. The first case is the example of Hull.
    const struct {
      Option option;
      Market market;
      double vol, price;
    } cases[] = {
        {{OptionType::put, 50.0, 5.0 / 12.0}, {50.0, 0.10}, 0.40, 4.284216},
        {{OptionType::put, 40.0, 1.0}, {36.0, 0.06}, 0.20, 4.486672},
        {{OptionType::put, 40.0, 2.0}, {44.0, 0.06}, 0.40, 5.646732},
        {{OptionType::put, 100.0, 1.0}, {100.0, 0.05, 0.03}, 0.25, 8.882702},
        {{OptionType::call, 100.0, 1.0}, {100.0, 0.03, 0.07}, 0.30, 10.040503},
        // Negative rates: the put is exercised between two boundaries, 35 is below the lower one.
        {{OptionType::put, 100.0, 5.0}, {100.0, -0.01, -0.03}, 0.08, 4.369826},
        {{OptionType::put, 100.0, 5.0}, {35.0, -0.01, -0.03}, 0.08, 65.022506},
    };
    for (const auto& c : cases) {
      const double price = fd_price(c.option, c.market, c.vol, Exercise::american,
                                    {.space_steps = 1000, .time_steps = 1000});
      near_abs(price, c.price, 6e-4, "reference " + std::to_string(c.price));
    }
  });

  test("the explicit scheme gives the same American price", [] {
    const Option option{OptionType::put, 100.0, 1.0};
    const double implicit =
        fd_price(option, market, vol, Exercise::american, {.space_steps = 400, .time_steps = 400});
    const double explicit_price =
        fd_price(option, market, vol, Exercise::american,
                 {.space_steps = 400, .time_steps = 5000, .scheme = Scheme::explicit_euler});
    near_abs(explicit_price, implicit, 2e-3);
  });

  test("an American call without dividend is never exercised early", [] {
    const Market stock{100.0, 0.05, 0.0};
    const FdConfig config{.space_steps = 400, .time_steps = 200};
    near_abs(fd_price(atm_call, stock, vol, Exercise::american, config),
             fd_price(atm_call, stock, vol, Exercise::european, config), 1e-10);
  });

  test("an American option is worth at least the payoff and the European option", [] {
    const FdConfig config{.space_steps = 400, .time_steps = 200};
    for (OptionType type : {OptionType::call, OptionType::put}) {
      const Option option{type, 100.0, 1.0};
      const Market high_yield{100.0, 0.05, 0.06};
      const FdSolution american = fd_solve(option, high_yield, vol, Exercise::american, config);
      const FdSolution european = fd_solve(option, high_yield, vol, Exercise::european, config);
      for (double spot = 60.0; spot <= 160.0; spot += 5.0) {
        const double payoff = std::max(type == OptionType::call ? spot - 100.0 : 100.0 - spot, 0.0);
        const std::string label = "S = " + std::to_string(spot);
        // The constraint holds at the grid points. Between them, interpolating across the exercise
        // boundary, where the curvature jumps, costs a few 1e-4 on this grid.
        is_true(american.price(spot) >= payoff - 1e-3, label + ", payoff");
        is_true(american.price(spot) >= european.price(spot) - 1e-10, label + ", European");
      }
    }
  });

  test("deep in the money the American put is exercised: value K - S, delta -1", [] {
    const FdSolution solution = fd_solve({OptionType::put, 100.0, 1.0}, market, vol,
                                         Exercise::american, {.space_steps = 800});
    near_abs(solution.price(65.0), 35.0, 1e-6, "price");
    near_abs(solution.delta(65.0), -1.0, 1e-6, "delta");
  });

  test("invalid configurations are rejected", [] {
    using Error = std::invalid_argument;
    const auto solve = [](double v, const FdConfig& config) {
      return fd_solve(atm_call, market, v, Exercise::european, config);
    };
    throws<Error>([&] { solve(0.0, {}); }, "zero volatility");
    throws<Error>([&] { solve(vol, {.space_steps = 101}); }, "odd number of space steps");
    throws<Error>([&] { solve(vol, {.time_steps = 0}); }, "no time step");
    throws<Error>([&] { solve(vol, {}).price(1e6); }, "spot outside the grid");
    throws<Error>([&] { solve(0.001, {.space_steps = 40}); }, "grid too coarse for the volatility");
  });

  return check::summary("finite_difference");
}
