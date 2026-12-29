#include "pricing/monte_carlo.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "pricing/normal.hpp"
#include "pricing/random.hpp"
#include "validate.hpp"

namespace pricing {

namespace {

// Means, variances and covariance of pairs (x, y), without storing the samples. The sums are taken
// around the first sample: a variance computed from raw sums of squares would lose digits when the
// mean is large compared with the standard deviation.
class PairStatistics {
 public:
  void add(double x, double y) {
    if (count_ == 0.0) {
      origin_x_ = x;
      origin_y_ = y;
    }
    const double dx = x - origin_x_;
    const double dy = y - origin_y_;
    count_ += 1.0;
    sum_x_ += dx;
    sum_y_ += dy;
    sum_xx_ += dx * dx;
    sum_yy_ += dy * dy;
    sum_xy_ += dx * dy;
  }

  Estimate estimate_x() const {
    const double scatter = std::max(sum_xx_ - sum_x_ * sum_x_ / count_, 0.0);
    return {origin_x_ + sum_x_ / count_, std::sqrt(scatter / (count_ - 1.0) / count_)};
  }

  // Mean of x - beta (y - mean of y), with the beta that minimises the variance. Estimating beta
  // on the same samples adds a bias of order 1 / count, negligible against the standard error.
  Estimate estimate_with_control(double true_mean_y) const {
    const double xx = sum_xx_ - sum_x_ * sum_x_ / count_;
    const double yy = sum_yy_ - sum_y_ * sum_y_ / count_;
    const double xy = sum_xy_ - sum_x_ * sum_y_ / count_;
    if (!(yy > 0.0)) return estimate_x();
    const double beta = xy / yy;
    const double mean_x = origin_x_ + sum_x_ / count_;
    const double mean_y = origin_y_ + sum_y_ / count_;
    const double residual = std::max(xx - beta * xy, 0.0);
    return {mean_x - beta * (mean_y - true_mean_y), std::sqrt(residual / (count_ - 2.0) / count_)};
  }

 private:
  double count_ = 0.0;
  double origin_x_ = 0.0, origin_y_ = 0.0;
  double sum_x_ = 0.0, sum_y_ = 0.0;
  double sum_xx_ = 0.0, sum_yy_ = 0.0, sum_xy_ = 0.0;
};

struct Sample {
  double payoff;
  double control;
};

struct PathGreeks {
  double delta, gamma, vega;
};

void validate(const McConfig& config) {
  // Three pairs at least: the control variate estimates two parameters.
  require(config.paths >= 6 && config.paths % 2 == 0, "paths must be even and at least 6");
}

double payoff(OptionType type, double spot, double strike) {
  return std::max(type == OptionType::call ? spot - strike : strike - spot, 0.0);
}

// Runs the simulation. `sample` maps a vector of independent normal draws to a discounted payoff
// and its control variate.
//
// With antithetic draws, the two halves of a pair are dependent: the independent samples are the
// averages of the pairs, and only they can enter the standard error.
template <typename SampleFunction>
Estimate simulate(const McConfig& config, int draws_per_path, double control_mean,
                  SampleFunction sample) {
  NormalGenerator normal(config.seed);
  std::vector<double> z(static_cast<std::size_t>(draws_per_path));
  PairStatistics statistics;

  const int samples = config.antithetic ? config.paths / 2 : config.paths;
  for (int i = 0; i < samples; ++i) {
    for (double& draw : z) draw = normal();
    Sample s = sample(z);
    if (config.antithetic) {
      for (double& draw : z) draw = -draw;
      const Sample mirror = sample(z);
      s = {0.5 * (s.payoff + mirror.payoff), 0.5 * (s.control + mirror.control)};
    }
    statistics.add(s.payoff, s.control);
  }
  return config.control_variate ? statistics.estimate_with_control(control_mean)
                                : statistics.estimate_x();
}

}  // namespace

Estimate mc_price(const Option& option, const Market& market, double vol, const McConfig& config) {
  validate(option, market, vol);
  validate(config);
  const double maturity = option.maturity;
  const double discount = std::exp(-market.rate * maturity);
  const double drift = (market.rate - market.dividend - 0.5 * vol * vol) * maturity;
  const double stdev = vol * std::sqrt(maturity);
  const double forward = market.spot * std::exp((market.rate - market.dividend) * maturity);

  return simulate(config, 1, forward, [&](const std::vector<double>& z) -> Sample {
    const double spot = market.spot * std::exp(drift + stdev * z[0]);
    return {discount * payoff(option.type, spot, option.strike), spot};
  });
}

Estimate mc_asian_price(const Option& option, const Market& market, double vol, int observations,
                        const McConfig& config) {
  validate(option, market, vol);
  validate(config);
  require(observations >= 1, "at least one observation is needed");
  const double step = option.maturity / observations;
  const double discount = std::exp(-market.rate * option.maturity);
  const double drift = (market.rate - market.dividend - 0.5 * vol * vol) * step;
  const double stdev = vol * std::sqrt(step);
  const double control_mean = geometric_asian_price(option, market, vol, observations);

  return simulate(config, observations, control_mean, [&](const std::vector<double>& z) -> Sample {
    double log_return = 0.0;  // ln(S_i / S_0)
    double sum = 0.0;
    double sum_of_logs = 0.0;
    for (const double draw : z) {
      log_return += drift + stdev * draw;
      sum += std::exp(log_return);
      sum_of_logs += log_return;
    }
    const double arithmetic = market.spot * sum / observations;
    const double geometric = market.spot * std::exp(sum_of_logs / observations);
    return {discount * payoff(option.type, arithmetic, option.strike),
            discount * payoff(option.type, geometric, option.strike)};
  });
}

double geometric_asian_price(const Option& option, const Market& market, double vol,
                             int observations) {
  validate(option, market, vol);
  require(observations >= 1, "at least one observation is needed");
  // ln G is the mean of ln S at the dates T/n, 2T/n, ..., T. It is normal, with
  //   mean      ln S + (r - q - vol^2 / 2) T (n + 1) / (2n)
  //   variance  vol^2 T (n + 1)(2n + 1) / (6 n^2)
  const double n = observations;
  const double mean_log =
      (market.rate - market.dividend - 0.5 * vol * vol) * option.maturity * (n + 1.0) / (2.0 * n);
  const double variance = vol * vol * option.maturity * (n + 1.0) * (2.0 * n + 1.0) / (6.0 * n * n);
  const double forward = market.spot * std::exp(mean_log + 0.5 * variance);  // mean of G
  const double discount = std::exp(-market.rate * option.maturity);
  const double sign = option.type == OptionType::call ? 1.0 : -1.0;
  if (variance == 0.0) return discount * std::max(sign * (forward - option.strike), 0.0);

  const double stdev = std::sqrt(variance);
  const double d1 = std::log(forward / option.strike) / stdev + 0.5 * stdev;
  const double d2 = d1 - stdev;
  return sign * discount * (forward * norm_cdf(sign * d1) - option.strike * norm_cdf(sign * d2));
}

McGreeks mc_greeks(const Option& option, const Market& market, double vol, const McConfig& config) {
  validate(option, market, vol);
  validate(config);
  require(vol > 0.0 && option.maturity > 0.0, "volatility and maturity must be positive");
  const double maturity = option.maturity;
  const double discount = std::exp(-market.rate * maturity);
  const double drift = (market.rate - market.dividend - 0.5 * vol * vol) * maturity;
  const double stdev = vol * std::sqrt(maturity);
  const double sign = option.type == OptionType::call ? 1.0 : -1.0;

  const auto path = [&](double z) -> PathGreeks {
    const double spot = market.spot * std::exp(drift + stdev * z);
    if (!(sign * (spot - option.strike) > 0.0)) return {};
    return {.delta = sign * discount * spot / market.spot,
            .gamma = sign * discount * option.strike * z / (market.spot * market.spot * stdev),
            .vega = sign * discount * spot * (std::sqrt(maturity) * z - vol * maturity)};
  };

  NormalGenerator normal(config.seed);
  PairStatistics delta, gamma, vega;
  const int samples = config.antithetic ? config.paths / 2 : config.paths;
  for (int i = 0; i < samples; ++i) {
    const double z = normal();
    PathGreeks g = path(z);
    if (config.antithetic) {
      const PathGreeks mirror = path(-z);
      g = {0.5 * (g.delta + mirror.delta), 0.5 * (g.gamma + mirror.gamma),
           0.5 * (g.vega + mirror.vega)};
    }
    delta.add(g.delta, 0.0);
    gamma.add(g.gamma, 0.0);
    vega.add(g.vega, 0.0);
  }
  return {delta.estimate_x(), gamma.estimate_x(), vega.estimate_x()};
}

}  // namespace pricing
