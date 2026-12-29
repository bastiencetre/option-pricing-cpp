#include "pricing/normal.hpp"

#include <stdexcept>

namespace pricing {

double norm_pdf(double /*x*/) { throw std::logic_error("norm_pdf is not implemented yet"); }

double norm_cdf(double /*x*/) { throw std::logic_error("norm_cdf is not implemented yet"); }

}  // namespace pricing
