#pragma once

#include <cstdint>
#include <random>

namespace pricing {

/// Independent standard normal draws, the same on every platform for a given seed.
///
/// The C++ standard fixes the output of std::mt19937_64 but not the algorithm of
/// std::normal_distribution: libstdc++ and libc++ return different draws. The uniform numbers are
/// therefore converted here, with the Box-Muller transform.
class NormalGenerator {
 public:
  explicit NormalGenerator(std::uint64_t seed) : engine_(seed) {}

  double operator()();

 private:
  double uniform();  // strictly between 0 and 1

  std::mt19937_64 engine_;
  double spare_ = 0.0;  // Box-Muller produces two draws at a time
  bool has_spare_ = false;
};

}  // namespace pricing
