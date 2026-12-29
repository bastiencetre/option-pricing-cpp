// Minimal test harness: the tests need nothing but a C++20 compiler.
//
// Each test file is a program made of test("name", [] { checks }) calls and a final summary().
// Every check compares with !(error <= tolerance), so that a NaN is always a failure.
#pragma once

#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <source_location>
#include <sstream>
#include <string>

namespace check {

inline int tests_run = 0;
inline int tests_failed = 0;

// State of the running test. Only the first failures are printed: a wrong formula fails on the
// whole grid of scenarios.
inline int failures = 0;
inline std::ostringstream details;
inline constexpr int max_printed = 3;

inline void fail(const std::string& message) {
  if (++failures <= max_printed) details << "        " << message << '\n';
}

inline std::string location(const std::source_location& where) {
  return std::string(where.file_name()) + ':' + std::to_string(where.line()) + ": ";
}

inline void compare(double got, double expected, double error, double tolerance,
                    const std::string& label, const std::source_location& where) {
  if (error <= tolerance) return;
  std::ostringstream message;
  message << location(where) << label << (label.empty() ? "" : ": ") << std::setprecision(17)
          << "got " << got << ", expected " << expected << std::setprecision(2) << " (error "
          << error << ", tolerance " << tolerance << ')';
  fail(message.str());
}

/// |got - expected| <= tolerance
inline void near_abs(double got, double expected, double tolerance, const std::string& label = "",
                     const std::source_location where = std::source_location::current()) {
  compare(got, expected, std::abs(got - expected), tolerance, label, where);
}

/// |got / expected - 1| <= tolerance
inline void near_rel(double got, double expected, double tolerance, const std::string& label = "",
                     const std::source_location where = std::source_location::current()) {
  compare(got, expected, std::abs((got - expected) / expected), tolerance, label, where);
}

inline void is_true(bool condition, const std::string& label,
                    const std::source_location where = std::source_location::current()) {
  if (!condition) fail(location(where) + label);
}

/// The call must throw an exception of type E.
template <typename E, typename Body>
void throws(Body body, const std::string& label,
            const std::source_location where = std::source_location::current()) {
  try {
    body();
  } catch (const E&) {
    return;
  } catch (const std::exception& e) {
    fail(location(where) + label + ": wrong exception: " + e.what());
    return;
  }
  fail(location(where) + label + ": no exception");
}

template <typename Body>
void test(const std::string& name, Body body) {
  ++tests_run;
  failures = 0;
  details.str("");
  try {
    body();
  } catch (const std::exception& e) {
    fail(e.what());
  }
  std::cout << (failures == 0 ? "  ok    " : "  FAIL  ") << name << '\n';
  if (failures == 0) return;
  ++tests_failed;
  std::cout << details.str();
  if (failures > max_printed) {
    std::cout << "        and " << failures - max_printed << " more\n";
  }
}

/// Prints the score and returns the exit code of the program.
inline int summary(const std::string& suite) {
  std::cout << suite << ": " << tests_run - tests_failed << '/' << tests_run << " tests passed\n\n";
  return tests_failed == 0 ? 0 : 1;
}

}  // namespace check
