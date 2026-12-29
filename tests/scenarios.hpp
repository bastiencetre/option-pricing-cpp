// Grid of ordinary market situations, for the tests that check a property and not a value.
#pragma once

#include <sstream>
#include <string>

#include "pricing/option.hpp"

struct Scenario {
  pricing::Option option;
  pricing::Market market;
  double vol;
};

inline std::string describe(const Scenario& s) {
  std::ostringstream os;
  os << (s.option.type == pricing::OptionType::call ? "call" : "put") << " S=" << s.market.spot
     << " K=" << s.option.strike << " T=" << s.option.maturity << " vol=" << s.vol
     << " r=" << s.market.rate << " q=" << s.market.dividend;
  return os.str();
}

/// Calls body(scenario) on 540 combinations.
template <typename Body>
void for_each_scenario(Body body) {
  using pricing::OptionType;
  for (OptionType type : {OptionType::call, OptionType::put})
    for (double spot : {70.0, 90.0, 100.0, 110.0, 140.0})
      for (double maturity : {0.1, 0.5, 2.0})
        for (double vol : {0.1, 0.25, 0.6})
          for (double rate : {-0.01, 0.0, 0.05})
            for (double dividend : {0.0, 0.03})
              body(Scenario{{type, 100.0, maturity}, {spot, rate, dividend}, vol});
}
