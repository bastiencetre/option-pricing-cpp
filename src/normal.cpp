#include "pricing/normal.hpp"

#include <cmath>
#include <numbers>

namespace pricing {

double norm_pdf(double x) {
  return std::numbers::inv_sqrtpi / std::numbers::sqrt2 * std::exp(-0.5 * x * x);
}

// erfc computes the small tail directly. With (1 + erf(x / sqrt(2))) / 2 the result would be the
// difference of two numbers close to 1, and N(-10) would come out as 0.
double norm_cdf(double x) { return 0.5 * std::erfc(-x / std::numbers::sqrt2); }

}  // namespace pricing
