#include "pricing/black_scholes.hpp"

#include <stdexcept>

#include "validate.hpp"

namespace pricing {

double bs_price(const Option& option, const Market& market, double vol) {
  validate(option, market, vol);
  throw std::logic_error("bs_price is not implemented yet");
}

Greeks bs_greeks(const Option& option, const Market& market, double vol) {
  validate(option, market, vol);
  throw std::logic_error("bs_greeks is not implemented yet");
}

}  // namespace pricing
