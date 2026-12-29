#include "pricing/implied_vol.hpp"

#include <stdexcept>

#include "validate.hpp"

namespace pricing {

std::optional<ImpliedVol> implied_vol(const Option& option, const Market& market,
                                      double /*price*/) {
  validate(option, market);
  throw std::logic_error("implied_vol is not implemented yet");
}

}  // namespace pricing
