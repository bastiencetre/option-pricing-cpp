#include "pricing/finite_difference.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include "validate.hpp"

namespace pricing {

namespace {

// Half width of the grid, in standard deviations of ln S_T beyond the spot and the strike.
constexpr double width_in_stdev = 6.0;

// The equation in x = ln S and in time to maturity: du/dtau = L u, with
//   L u = (vol^2 / 2) u_xx + (r - q - vol^2 / 2) u_x - r u.
// Its coefficients are constant, which is the reason for the change of variable. With central
// differences, (L u)_i = down u_{i-1} + centre u_i + up u_{i+1}.
struct Operator {
  double down, centre, up;
};

Operator discretise(const Market& market, double vol, double dx) {
  const double diffusion = 0.5 * vol * vol / (dx * dx);
  const double convection = 0.5 * (market.rate - market.dividend - 0.5 * vol * vol) / dx;
  return {diffusion - convection, -2.0 * diffusion - market.rate, diffusion + convection};
}

class Solver {
 public:
  Solver(const Option& option, const Market& market, double vol, Exercise exercise, int space_steps)
      : option_(option),
        market_(market),
        american_(exercise == Exercise::american),
        size_(static_cast<std::size_t>(space_steps)) {
    const double drift = market.rate - market.dividend - 0.5 * vol * vol;
    const double half_width = std::abs(std::log(market.spot / option.strike)) +
                              width_in_stdev * vol * std::sqrt(option.maturity) +
                              std::abs(drift) * option.maturity;
    dx_ = 2.0 * half_width / space_steps;
    operator_ = discretise(market, vol, dx_);
    // A negative coefficient would let the scheme produce negative prices, and Brennan-Schwartz
    // relies on its absence.
    require(operator_.down >= 0.0 && operator_.up >= 0.0,
            "space_steps is too small for such a low volatility");

    spots_.resize(size_ + 1);
    payoff_.resize(size_ + 1);
    for (std::size_t i = 0; i <= size_; ++i) {
      const double offset = static_cast<double>(i) - 0.5 * space_steps;
      spots_[i] = option.strike * std::exp(offset * dx_);
      payoff_[i] = std::max(sign() * (spots_[i] - option.strike), 0.0);
    }
    values_ = payoff_;
    next_.resize(size_ + 1);
    diagonal_.resize(size_ + 1);
    rhs_.resize(size_ + 1);
  }

  // One step of the theta scheme: (I - theta dt L) u_new = (I + (1 - theta) dt L) u_old.
  // theta = 0 is the explicit scheme, 1 the implicit one and 1/2 Crank-Nicolson.
  void step(double dt, double theta) {
    time_ += dt;
    const double old_weight = (1.0 - theta) * dt;
    for (std::size_t i = 1; i < size_; ++i) {
      rhs_[i] =
          values_[i] + old_weight * (operator_.down * values_[i - 1] +
                                     operator_.centre * values_[i] + operator_.up * values_[i + 1]);
    }
    next_[0] = boundary(0);
    next_[size_] = boundary(size_);

    if (theta == 0.0) {
      for (std::size_t i = 1; i < size_; ++i) next_[i] = floor(rhs_[i], i);
    } else {
      solve_implicit(theta * dt);
    }
    std::swap(values_, next_);
  }

  FdSolution solution() const { return {std::log(option_.strike), dx_, values_}; }

 private:
  double sign() const { return option_.type == OptionType::call ? 1.0 : -1.0; }

  double floor(double value, std::size_t i) const {
    return american_ ? std::max(value, payoff_[i]) : value;
  }

  // Far from the strike the option is either worthless or certain to be exercised.
  double boundary(std::size_t i) const {
    const double forward_value = sign() * (spots_[i] * std::exp(-market_.dividend * time_) -
                                           option_.strike * std::exp(-market_.rate * time_));
    return floor(std::max(forward_value, 0.0), i);
  }

  // Solves the tridiagonal system -a u_{i-1} + b u_i - c u_{i+1} = rhs by Gaussian elimination.
  //
  // For an American option the constraint u >= payoff is applied during the back substitution.
  // This gives the exact solution of the constrained problem provided that the substitution starts
  // from the exercise region: low spots for a put, high spots for a call (Brennan and Schwartz).
  // `node` numbers the points from that side.
  void solve_implicit(double weight) {
    const bool from_low = option_.type == OptionType::put;
    const auto node = [this, from_low](std::size_t j) { return from_low ? j : size_ - j; };
    const double towards_exercise = weight * (from_low ? operator_.down : operator_.up);
    const double away = weight * (from_low ? operator_.up : operator_.down);
    const double centre = 1.0 - weight * operator_.centre;

    // Elimination, from the worthless side: removes the unknown j + 1 from equation j.
    double pivot = centre;
    double carried = next_[node(size_)];
    diagonal_[size_ - 1] = pivot;
    rhs_[node(size_ - 1)] += away * carried;
    for (std::size_t j = size_ - 2; j >= 1; --j) {
      const double factor = away / pivot;
      pivot = centre - factor * towards_exercise;
      diagonal_[j] = pivot;
      rhs_[node(j)] += factor * rhs_[node(j + 1)];
    }
    // Substitution, from the exercise side.
    for (std::size_t j = 1; j < size_; ++j) {
      const std::size_t i = node(j);
      next_[i] = floor((rhs_[i] + towards_exercise * next_[node(j - 1)]) / diagonal_[j], i);
    }
  }

  Option option_;
  Market market_;
  bool american_;
  std::size_t size_;  // number of space steps: the nodes are 0, ..., size_
  double dx_ = 0.0;
  double time_ = 0.0;  // time to maturity reached so far
  Operator operator_{};
  std::vector<double> spots_, payoff_, values_, next_, diagonal_, rhs_;
};

}  // namespace

FdSolution fd_solve(const Option& option, const Market& market, double vol, Exercise exercise,
                    const FdConfig& config) {
  validate(option, market, vol);
  require(vol > 0.0 && option.maturity > 0.0, "volatility and maturity must be positive");
  require(config.space_steps >= 8 && config.space_steps % 2 == 0,
          "space_steps must be even and at least 8");
  require(config.time_steps >= 1, "at least one time step is needed");
  require(config.smoothing_steps >= 0, "smoothing_steps must not be negative");

  Solver solver(option, market, vol, exercise, config.space_steps);
  const double dt = option.maturity / config.time_steps;
  for (int n = 0; n < config.time_steps; ++n) {
    if (config.scheme == Scheme::explicit_euler) {
      solver.step(dt, 0.0);
    } else if (config.scheme == Scheme::implicit_euler) {
      solver.step(dt, 1.0);
    } else if (n < config.smoothing_steps) {
      solver.step(0.5 * dt, 1.0);
      solver.step(0.5 * dt, 1.0);
    } else {
      solver.step(dt, 0.5);
    }
  }
  return solver.solution();
}

double fd_price(const Option& option, const Market& market, double vol, Exercise exercise,
                const FdConfig& config) {
  return fd_solve(option, market, vol, exercise, config).price(market.spot);
}

// Interpolation by the polynomial of degree 4 through the five nearest nodes. Its error is
// smaller than that of the scheme.
FdSolution::Local FdSolution::interpolate(double spot) const {
  require(spot > 0.0, "spot must be positive");
  const double last = static_cast<double>(values_.size() - 1);
  const double position = (std::log(spot) - log_strike_) / dx_ + 0.5 * last;
  require(position >= 0.0 && position <= last, "spot outside the grid");
  const double centre = std::clamp(std::round(position), 2.0, last - 2.0);
  const double t = position - centre;
  const double* u = values_.data() + static_cast<std::ptrdiff_t>(centre);

  // Central differences at the middle node: derivatives of the polynomial at t = 0.
  const double c1 = (u[-2] - 8.0 * u[-1] + 8.0 * u[1] - u[2]) / 12.0;
  const double c2 = (-u[-2] + 16.0 * u[-1] - 30.0 * u[0] + 16.0 * u[1] - u[2]) / 12.0;
  const double c3 = (-u[-2] + 2.0 * u[-1] - 2.0 * u[1] + u[2]) / 2.0;
  const double c4 = u[-2] - 4.0 * u[-1] + 6.0 * u[0] - 4.0 * u[1] + u[2];
  return {u[0] + t * (c1 + t * (c2 / 2.0 + t * (c3 / 6.0 + t * c4 / 24.0))),
          (c1 + t * (c2 + t * (c3 / 2.0 + t * c4 / 6.0))) / dx_,
          (c2 + t * (c3 + t * c4 / 2.0)) / (dx_ * dx_)};
}

double FdSolution::price(double spot) const { return interpolate(spot).value; }

// Chain rule with x = ln S: V_S = u_x / S and V_SS = (u_xx - u_x) / S^2.
double FdSolution::delta(double spot) const { return interpolate(spot).slope / spot; }

double FdSolution::gamma(double spot) const {
  const Local local = interpolate(spot);
  return (local.curvature - local.slope) / (spot * spot);
}

}  // namespace pricing
