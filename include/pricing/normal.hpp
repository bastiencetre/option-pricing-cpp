#pragma once

namespace pricing {

/// Density of the standard normal distribution.
double norm_pdf(double x);

/// P(Z <= x) for a standard normal variable Z.
///
/// The relative error stays small in the left tail, where the result is tiny (about 1e-23 at
/// x = -10). Minus and plus infinity are valid arguments.
double norm_cdf(double x);

}  // namespace pricing
