#include "pricing/random.hpp"

#include <cmath>
#include <numbers>

namespace pricing {

double NormalGenerator::uniform() {
  // The 53 high bits give a point of a regular grid. The half step excludes 0, whose logarithm is
  // infinite.
  return (static_cast<double>(engine_() >> 11) + 0.5) * 0x1.0p-53;
}

double NormalGenerator::operator()() {
  if (has_spare_) {
    has_spare_ = false;
    return spare_;
  }
  // (Z1, Z2) has a uniform angle and a squared radius that is exponential with mean 2.
  const double radius = std::sqrt(-2.0 * std::log(uniform()));
  const double angle = 2.0 * std::numbers::pi * uniform();
  spare_ = radius * std::sin(angle);
  has_spare_ = true;
  return radius * std::cos(angle);
}

}  // namespace pricing
