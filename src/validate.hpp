// Input checks shared by the pricers. A NaN fails every comparison below, so it is rejected too.
#pragma once

#include <cmath>
#include <stdexcept>

#include "pricing/option.hpp"

namespace pricing {

inline void require(bool condition, const char* message) {
  if (!condition) throw std::invalid_argument(message);
}

inline void validate(const Option& option, const Market& market) {
  require(option.strike > 0.0 && std::isfinite(option.strike), "strike must be positive");
  require(option.maturity >= 0.0 && std::isfinite(option.maturity),
          "maturity must not be negative");
  require(market.spot > 0.0 && std::isfinite(market.spot), "spot must be positive");
  require(std::isfinite(market.rate), "rate must be finite");
  require(std::isfinite(market.dividend), "dividend yield must be finite");
}

inline void validate(const Option& option, const Market& market, double vol) {
  validate(option, market);
  require(vol >= 0.0 && std::isfinite(vol), "volatility must not be negative");
}

}  // namespace pricing
