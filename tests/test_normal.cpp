#include <limits>
#include <string>

#include "check.hpp"
#include "pricing/normal.hpp"
#include "reference_values.hpp"

using check::near_abs;
using check::near_rel;
using check::test;
using pricing::norm_cdf;
using pricing::norm_pdf;

int main() {
  const double infinity = std::numeric_limits<double>::infinity();

  test("density at 0 and 1", [] {
    near_rel(norm_pdf(0.0), 0.3989422804014327, 1e-15);
    near_rel(norm_pdf(1.0), 0.24197072451914337, 1e-15);
    near_rel(norm_pdf(-1.0), 0.24197072451914337, 1e-15);
  });

  test("distribution function against numerical integration, far left tail included", [] {
    for (const auto& ref : normal_references) {
      near_rel(norm_cdf(ref.x), ref.cdf, 1e-12, "x = " + std::to_string(ref.x));
    }
  });

  test("symmetry N(x) + N(-x) = 1", [] {
    for (double x = 0.0; x <= 8.0; x += 0.25) {
      near_abs(norm_cdf(x) + norm_cdf(-x), 1.0, 1e-15, "x = " + std::to_string(x));
    }
  });

  test("the density is the derivative of the distribution function", [] {
    const double h = 1e-4;
    for (double x = -5.0; x <= 5.0; x += 0.25) {
      const double slope = (norm_cdf(x + h) - norm_cdf(x - h)) / (2.0 * h);
      near_abs(norm_pdf(x), slope, 1e-8, "x = " + std::to_string(x));
    }
  });

  test("values at infinity", [infinity] {
    near_abs(norm_cdf(-infinity), 0.0, 0.0);
    near_abs(norm_cdf(infinity), 1.0, 0.0);
    near_abs(norm_pdf(-infinity), 0.0, 0.0);
    near_abs(norm_pdf(infinity), 0.0, 0.0);
  });

  return check::summary("normal");
}
