#pragma once

#include <utility>
#include <vector>

#include "pricing/option.hpp"

namespace pricing {

enum class Exercise { european, american };

/// Time discretisation of the Black-Scholes equation.
enum class Scheme {
  explicit_euler,  ///< order 1 in time, unstable unless dt <= dx^2 / vol^2
  implicit_euler,  ///< order 1 in time, always stable
  crank_nicolson,  ///< order 2 in time, stable, but slow to damp the kink of the payoff
};

struct FdConfig {
  int space_steps = 400;  ///< even and at least 8, so that the strike is a grid point
  int time_steps = 400;
  Scheme scheme = Scheme::crank_nicolson;
  /// Number of initial Crank-Nicolson steps replaced by two implicit half steps each. They damp
  /// the high frequencies created by the kink of the payoff (Rannacher, 1984). 0 disables them.
  int smoothing_steps = 2;
};

/// Option values at the valuation date on the whole grid of spots, interpolated between the nodes.
/// For an American option, the interpolation is only accurate to order dx^2 at the exercise
/// boundary, where the second derivative jumps.
class FdSolution {
 public:
  FdSolution(double log_strike, double dx, std::vector<double> values)
      : log_strike_(log_strike), dx_(dx), values_(std::move(values)) {}

  double price(double spot) const;
  double delta(double spot) const;
  double gamma(double spot) const;

 private:
  struct Local {
    double value, slope, curvature;  // with respect to ln S
  };
  Local interpolate(double spot) const;

  double log_strike_;  // abscissa of the middle of the grid
  double dx_;
  std::vector<double> values_;
};

/// Solves the Black-Scholes equation in x = ln S, backwards from the payoff.
///
/// The American option is a free boundary problem: the value may not fall below the payoff. Each
/// time step solves the resulting linear complementarity problem exactly with the algorithm of
/// Brennan and Schwartz (1977). An explicit step simply takes the maximum with the payoff.
///
/// The algorithm assumes a single exercise boundary. There can be two with negative rates (put with
/// q < r < 0, call with r < q < 0): the solution of each step is then only approximate.
///
/// Throws std::invalid_argument if the volatility or the maturity is zero, or if the grid is too
/// coarse for a volatility that is tiny compared with the rates: |r - q - vol^2 / 2| dx > vol^2.
FdSolution fd_solve(const Option& option, const Market& market, double vol, Exercise exercise,
                    const FdConfig& config);

/// Price at the current spot.
double fd_price(const Option& option, const Market& market, double vol, Exercise exercise,
                const FdConfig& config);

}  // namespace pricing
