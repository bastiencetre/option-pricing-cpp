// Python module option_pricing: a thin layer over the C++ library, without any formula.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <array>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "pricing/black_scholes.hpp"
#include "pricing/finite_difference.hpp"
#include "pricing/hedging.hpp"
#include "pricing/implied_vol.hpp"
#include "pricing/monte_carlo.hpp"

namespace py = pybind11;
using namespace pricing;

namespace {

using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;

OptionType parse_kind(const std::string& kind) {
  if (kind == "call") return OptionType::call;
  if (kind == "put") return OptionType::put;
  throw std::invalid_argument("kind must be 'call' or 'put'");
}

Exercise parse_exercise(const std::string& exercise) {
  if (exercise == "european") return Exercise::european;
  if (exercise == "american") return Exercise::american;
  throw std::invalid_argument("exercise must be 'european' or 'american'");
}

Scheme parse_scheme(const std::string& scheme) {
  if (scheme == "explicit") return Scheme::explicit_euler;
  if (scheme == "implicit") return Scheme::implicit_euler;
  if (scheme == "crank_nicolson") return Scheme::crank_nicolson;
  throw std::invalid_argument("scheme must be 'explicit', 'implicit' or 'crank_nicolson'");
}

// The five greeks come from one evaluation, so the arrays are broadcast here and not by
// py::vectorize, which returns a single array.
py::dict greeks(const std::string& kind, const py::object& spot, const py::object& strike,
                const py::object& maturity, const py::object& rate, const py::object& vol,
                const py::object& dividend) {
  const OptionType type = parse_kind(kind);
  const py::sequence inputs = py::module_::import("numpy").attr("broadcast_arrays")(
      spot, strike, maturity, rate, vol, dividend);
  std::array<Array, 6> in;
  for (std::size_t k = 0; k < in.size(); ++k) in[k] = inputs[k].cast<Array>();

  const std::vector<py::ssize_t> shape(in[0].shape(), in[0].shape() + in[0].ndim());
  std::array<Array, 5> out;
  for (Array& array : out) array = Array(shape);
  for (py::ssize_t i = 0; i < in[0].size(); ++i) {
    const Greeks g =
        bs_greeks({type, in[1].data()[i], in[2].data()[i]},
                  {in[0].data()[i], in[3].data()[i], in[5].data()[i]}, in[4].data()[i]);
    const std::array<double, 5> values{g.delta, g.gamma, g.vega, g.theta, g.rho};
    for (std::size_t k = 0; k < out.size(); ++k) out[k].mutable_data()[i] = values[k];
  }
  py::dict result;
  const std::array<const char*, 5> names{"delta", "gamma", "vega", "theta", "rho"};
  for (std::size_t k = 0; k < out.size(); ++k) result[names[k]] = out[k];
  return result;
}

}  // namespace

PYBIND11_MODULE(option_pricing, m) {
  using namespace py::literals;
  m.doc() = "Option pricing in C++20: Black-Scholes, Monte Carlo, finite differences, hedging.";

  m.def(
      "price",
      [](const std::string& kind, const Array& spot, const Array& strike, const Array& maturity,
         const Array& rate, const Array& vol, const Array& dividend) {
        const OptionType type = parse_kind(kind);
        return py::vectorize([type](double s, double k, double t, double r, double v, double q) {
          return bs_price({type, k, t}, {s, r, q}, v);
        })(spot, strike, maturity, rate, vol, dividend);
      },
      "kind"_a, "spot"_a, "strike"_a, "maturity"_a, "rate"_a, "vol"_a, "dividend"_a = 0.0,
      "Black-Scholes price. Every number can be an array: the usual broadcasting rules apply.");

  m.def("greeks", &greeks, "kind"_a, "spot"_a, "strike"_a, "maturity"_a, "rate"_a, "vol"_a,
        "dividend"_a = 0.0, "Dictionary of arrays: delta, gamma, vega, theta (per year), rho.");

  m.def(
      "implied_vol",
      [](const std::string& kind, const Array& price, const Array& spot, const Array& strike,
         const Array& maturity, const Array& rate, const Array& dividend) {
        const OptionType type = parse_kind(kind);
        return py::vectorize([type](double p, double s, double k, double t, double r, double q) {
          const auto result = implied_vol({type, k, t}, {s, r, q}, p);
          return result ? result->vol : std::numeric_limits<double>::quiet_NaN();
        })(price, spot, strike, maturity, rate, dividend);
      },
      "kind"_a, "price"_a, "spot"_a, "strike"_a, "maturity"_a, "rate"_a, "dividend"_a = 0.0,
      "Implied volatility, NaN where the price does not determine one.");

  py::class_<Estimate>(m, "Estimate")
      .def_readonly("value", &Estimate::value)
      .def_readonly("std_error", &Estimate::std_error)
      .def("__repr__", [](const Estimate& e) {
        return "Estimate(value=" + std::to_string(e.value) +
               ", std_error=" + std::to_string(e.std_error) + ")";
      });

  m.def(
      "mc_price",
      [](const std::string& kind, double spot, double strike, double maturity, double rate,
         double vol, double dividend, int paths, std::uint64_t seed, bool antithetic,
         bool control_variate) {
        return mc_price({parse_kind(kind), strike, maturity}, {spot, rate, dividend}, vol,
                        {paths, seed, antithetic, control_variate});
      },
      "kind"_a, "spot"_a, "strike"_a, "maturity"_a, "rate"_a, "vol"_a, "dividend"_a = 0.0,
      "paths"_a = 100'000, "seed"_a = 42, "antithetic"_a = false, "control_variate"_a = false,
      py::call_guard<py::gil_scoped_release>(), "European option by Monte Carlo.");

  m.def(
      "mc_asian_price",
      [](const std::string& kind, double spot, double strike, double maturity, double rate,
         double vol, double dividend, int observations, int paths, std::uint64_t seed,
         bool antithetic, bool control_variate) {
        return mc_asian_price({parse_kind(kind), strike, maturity}, {spot, rate, dividend}, vol,
                              observations, {paths, seed, antithetic, control_variate});
      },
      "kind"_a, "spot"_a, "strike"_a, "maturity"_a, "rate"_a, "vol"_a, "dividend"_a = 0.0,
      "observations"_a = 12, "paths"_a = 100'000, "seed"_a = 42, "antithetic"_a = false,
      "control_variate"_a = false, py::call_guard<py::gil_scoped_release>(),
      "Option on the arithmetic average by Monte Carlo.");

  py::class_<FdSolution>(m, "FdSolution")
      .def("price", py::vectorize(&FdSolution::price), "spot"_a)
      .def("delta", py::vectorize(&FdSolution::delta), "spot"_a)
      .def("gamma", py::vectorize(&FdSolution::gamma), "spot"_a);

  m.def(
      "fd_solve",
      [](const std::string& kind, double spot, double strike, double maturity, double rate,
         double vol, double dividend, const std::string& exercise, int space_steps, int time_steps,
         const std::string& scheme, int smoothing_steps) {
        return fd_solve({parse_kind(kind), strike, maturity}, {spot, rate, dividend}, vol,
                        parse_exercise(exercise),
                        {space_steps, time_steps, parse_scheme(scheme), smoothing_steps});
      },
      "kind"_a, "spot"_a, "strike"_a, "maturity"_a, "rate"_a, "vol"_a, "dividend"_a = 0.0,
      "exercise"_a = "european", "space_steps"_a = 400, "time_steps"_a = 400,
      "scheme"_a = "crank_nicolson", "smoothing_steps"_a = 2,
      py::call_guard<py::gil_scoped_release>(),
      "Finite difference solution on a grid of spots around `spot` and `strike`.");

  m.def(
      "hedge_pnl",
      [](const std::string& kind, double spot, double strike, double maturity, double rate,
         double implied_vol, double hedge_vol, double realized_vol, double dividend, double drift,
         double cost, int rebalancings, int paths, std::uint64_t seed) {
        std::vector<double> pnl;
        {
          const py::gil_scoped_release release;
          pnl = hedge_pnl(
              {parse_kind(kind), strike, maturity}, {spot, rate, dividend},
              {implied_vol, hedge_vol, realized_vol, drift, cost, rebalancings, paths, seed});
        }
        return Array(static_cast<py::ssize_t>(pnl.size()), pnl.data());
      },
      "kind"_a, "spot"_a, "strike"_a, "maturity"_a, "rate"_a, "implied_vol"_a, "hedge_vol"_a,
      "realized_vol"_a, "dividend"_a = 0.0, "drift"_a = 0.0, "cost"_a = 0.0, "rebalancings"_a = 1,
      "paths"_a = 10'000, "seed"_a = 42,
      "Discounted P&L of a seller who hedges in delta, one value per path.");
}
