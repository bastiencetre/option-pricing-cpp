#pragma once

namespace pricing {

enum class OptionType { call, put };

/// Vanilla option contract. The exercise style is chosen by the pricer, not by the contract.
struct Option {
  OptionType type;
  double strike;    ///< K > 0
  double maturity;  ///< T >= 0, in years
};

/// Observable market data. The rates are annual and continuously compounded.
///
/// The volatility is deliberately left out: it is the one input that cannot be observed. Every
/// pricer takes it as a separate argument, and implied_vol() solves for it.
struct Market {
  double spot;            ///< S > 0
  double rate;            ///< r, may be negative
  double dividend = 0.0;  ///< q: dividend yield, foreign rate (FX) or r itself (futures)
};

}  // namespace pricing
