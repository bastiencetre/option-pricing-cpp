#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "check.hpp"
#include "pricing/black_scholes.hpp"
#include "pricing/monte_carlo.hpp"
#include "pricing/random.hpp"

using check::is_true;
using check::near_abs;
using check::near_rel;
using check::test;
using check::throws;
using pricing::bs_greeks;
using pricing::bs_price;
using pricing::Estimate;
using pricing::geometric_asian_price;
using pricing::Greeks;
using pricing::Market;
using pricing::mc_asian_price;
using pricing::mc_greeks;
using pricing::mc_price;
using pricing::McConfig;
using pricing::McGreeks;
using pricing::Option;
using pricing::OptionType;

namespace {

const Market market{.spot = 100.0, .rate = 0.05, .dividend = 0.02};
const double vol = 0.25;

const Option options[] = {
    {OptionType::call, 90.0, 0.5},
    {OptionType::call, 110.0, 1.0},
    {OptionType::put, 100.0, 1.0},
};

// The four combinations of variance reduction.
std::vector<McConfig> all_methods(int paths) {
  std::vector<McConfig> methods;
  for (bool antithetic : {false, true})
    for (bool control : {false, true})
      methods.push_back(
          {.paths = paths, .seed = 7, .antithetic = antithetic, .control_variate = control});
  return methods;
}

std::string describe(const McConfig& config) {
  return std::string(config.antithetic ? "antithetic" : "independent") +
         (config.control_variate ? " + control" : "");
}

// The true value must lie within 4 standard errors. A correct estimator fails once in 16000, and
// the seeds are fixed: the result is the same at every run.
void covers(const Estimate& estimate, double expected, const std::string& label) {
  near_abs(estimate.value, expected, 4.0 * estimate.std_error, label);
}

// Mean and standard deviation of the values returned by `run(seed)`, and mean standard error.
struct Repeated {
  double mean, std_dev, reported_error;
};

template <typename Run>
Repeated repeat(int runs, Run run) {
  double sum = 0.0, sum_of_squares = 0.0, sum_of_errors = 0.0;
  for (int i = 0; i < runs; ++i) {
    const Estimate e = run(static_cast<std::uint64_t>(1000 + i));
    sum += e.value;
    sum_of_squares += e.value * e.value;
    sum_of_errors += e.std_error;
  }
  const double mean = sum / runs;
  return {mean, std::sqrt((sum_of_squares / runs - mean * mean) * runs / (runs - 1.0)),
          sum_of_errors / runs};
}

}  // namespace

int main() {
  test("the normal draws are the same on every platform", [] {
    pricing::NormalGenerator normal(42);
    for (double expected :
         {-0.48121769980184498, -0.57453687389830577, 0.49458385623521328, 0.57012155220737415}) {
      near_abs(normal(), expected, 1e-14);
    }
  });

  test("the draws have the moments of a standard normal variable", [] {
    pricing::NormalGenerator normal(1);
    const int n = 1'000'000;
    double m1 = 0.0, m2 = 0.0, m3 = 0.0, m4 = 0.0, below = 0.0, products = 0.0, previous = 0.0;
    for (int i = 0; i < n; ++i) {
      const double z = normal();
      m1 += z / n;
      m2 += z * z / n;
      m3 += z * z * z / n;
      m4 += z * z * z * z / n;
      below += (z < -1.96 ? 1.0 : 0.0) / n;
      products += z * previous / n;
      previous = z;
    }
    // Tolerances: 4 standard deviations of each empirical mean.
    near_abs(m1, 0.0, 4.0 * std::sqrt(1.0 / n), "mean");
    near_abs(m2, 1.0, 4.0 * std::sqrt(2.0 / n), "variance");
    near_abs(m3, 0.0, 4.0 * std::sqrt(15.0 / n), "third moment");
    near_abs(m4, 3.0, 4.0 * std::sqrt(96.0 / n), "fourth moment");
    near_abs(below, 0.025, 4.0 * std::sqrt(0.025 / n), "P(Z < -1.96)");
    near_abs(products, 0.0, 4.0 * std::sqrt(1.0 / n), "correlation of successive draws");
  });

  test("European prices agree with the closed form", [] {
    for (const Option& option : options) {
      for (const McConfig& config : all_methods(200'000)) {
        covers(mc_price(option, market, vol, config), bs_price(option, market, vol),
               describe(config) + ", K = " + std::to_string(option.strike));
      }
    }
  });

  test("the reported standard error is the true dispersion of the results", [] {
    // 400 independent runs: the observed standard deviation is known within 3.5 %.
    for (McConfig config : all_methods(2'000)) {
      const Repeated r = repeat(400, [&config](std::uint64_t seed) {
        config.seed = seed;
        return mc_price(options[0], market, vol, config);
      });
      near_rel(r.std_dev, r.reported_error, 0.14, describe(config));
    }
  });

  test("the error decreases like 1 / sqrt(paths)", [] {
    const auto dispersion = [](int paths) {
      return repeat(400,
                    [paths](std::uint64_t seed) {
                      return mc_price(options[1], market, vol, {.paths = paths, .seed = seed});
                    })
          .std_dev;
    };
    near_rel(dispersion(500) / dispersion(8'000), 4.0, 0.2, "16 times more paths");
  });

  test("variance reduction works, at equal number of simulated payoffs", [] {
    const auto error = [](const McConfig& config) {
      return mc_price(options[0], market, vol, config).std_error;
    };
    const std::vector<McConfig> methods = all_methods(100'000);
    is_true(error(methods[1]) < 0.5 * error(methods[0]), "control variate");
    is_true(error(methods[2]) < 0.8 * error(methods[0]), "antithetic draws");
  });

  test("geometric Asian option: closed form against simulation", [] {
    // Without volatility the average is known. With one observation the option is European.
    near_rel(geometric_asian_price(options[1], market, vol, 1), bs_price(options[1], market, vol),
             1e-12, "one observation, call");
    near_rel(geometric_asian_price(options[2], market, vol, 1), bs_price(options[2], market, vol),
             1e-12, "one observation, put");
    // Independent simulation of ln G, from the definition of the average.
    const int n = 5, paths = 200'000;
    const double dt = 1.0 / n;
    pricing::NormalGenerator normal(3);
    double sum = 0.0, sum_of_squares = 0.0;
    for (int i = 0; i < paths; ++i) {
      double log_spot = std::log(100.0), mean_log = 0.0;
      for (int k = 0; k < n; ++k) {
        log_spot += (0.05 - 0.02 - 0.5 * vol * vol) * dt + vol * std::sqrt(dt) * normal();
        mean_log += log_spot / n;
      }
      const double payoff = std::exp(-0.05) * std::max(100.0 - std::exp(mean_log), 0.0);
      sum += payoff / paths;
      sum_of_squares += payoff * payoff / paths;
    }
    const Estimate simulated{sum, std::sqrt((sum_of_squares - sum * sum) / paths)};
    covers(simulated, geometric_asian_price(options[2], market, vol, n), "5 observations, put");
  });

  test("arithmetic Asian option against numerical integration", [] {
    // Reference: scripts/asian_reference.py.
    const Option option{OptionType::call, 100.0, 1.0};
    const Market stock{100.0, 0.05};
    for (const McConfig& config : all_methods(100'000)) {
      covers(mc_asian_price(option, stock, 0.2, 12, config), 6.156040766433, describe(config));
    }
  });

  test("the geometric control removes almost all the variance of the Asian option", [] {
    const Option option{OptionType::call, 100.0, 1.0};
    const Market stock{100.0, 0.05};
    const auto methods = all_methods(100'000);
    const double plain = mc_asian_price(option, stock, 0.2, 12, methods[0]).std_error;
    const double control = mc_asian_price(option, stock, 0.2, 12, methods[1]).std_error;
    is_true(plain / control > 20.0, "error divided by " + std::to_string(plain / control));
  });

  test("Asian option with one observation is a European option", [] {
    for (const Option& option : options) {
      const McConfig config{.paths = 100'000, .seed = 11};
      near_rel(mc_asian_price(option, market, vol, 1, config).value,
               mc_price(option, market, vol, config).value, 1e-12);
    }
  });

  test("greeks agree with the closed form", [] {
    for (const Option& option : options) {
      for (bool antithetic : {false, true}) {
        const McGreeks simulated =
            mc_greeks(option, market, vol, {.paths = 400'000, .seed = 5, .antithetic = antithetic});
        const Greeks exact = bs_greeks(option, market, vol);
        const std::string label = "K = " + std::to_string(option.strike);
        covers(simulated.delta, exact.delta, label + ", delta");
        covers(simulated.gamma, exact.gamma, label + ", gamma");
        covers(simulated.vega, exact.vega, label + ", vega");
      }
    }
  });

  test("invalid configurations are rejected", [] {
    using Error = std::invalid_argument;
    throws<Error>([] { mc_price(options[0], market, vol, {.paths = 0}); }, "no path");
    throws<Error>([] { mc_price(options[0], market, vol, {.paths = 101}); }, "odd number");
    throws<Error>([] { mc_price(options[0], market, vol, {.paths = 4}); }, "too few paths");
    for (const McConfig& config : all_methods(6)) {
      is_true(std::isfinite(mc_price(options[0], market, vol, config).std_error),
              "6 paths, " + describe(config));
    }
    throws<Error>([] { mc_asian_price(options[0], market, vol, 0, {}); }, "no observation");
    throws<Error>([] { mc_greeks(options[0], market, 0.0, {}); }, "zero volatility");
  });

  return check::summary("monte_carlo");
}
