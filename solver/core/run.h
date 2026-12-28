// The run around the solver: iteration control, convergence rule, lift control, output files (docs/OUTPUT.md).
#pragma once
#include <functional>
#include <memory>
#include <string>
#include "case.h"
#include "mesh.h"
#include "solver.h"

struct RunOptions {
  std::string case_path, grid_dir, out_dir, restart_dir, device = "cpu", precision = "single";
  int max_iter = 20000, sweeps = 20;
  double sst_a1 = 0.31;          // stress cap of the SST model
  double cfl_max = 0;            // 0 = default
  double orders = 4;             // orders of magnitude the residuals must fall; never below 4
};

// Runs the iterations of a Solver<float> somewhere else. The host solver keeps mesh, constants and start values, and
// receives what forces() and the output need; its state, geometry and eddy viscosity are the device's own memory. metal/device.cpp has the GPU version.
struct Device {
  virtual ~Device() = default;
  virtual void start() = 0;             // residual of the uploaded state
  virtual void step(double cfl) = 0;    // save, advance, residual; takes over changed constants from the host first
  virtual void back() = 0;              // the saved state again, and its residual
  virtual Norms norms() const = 0;      // of the present residual
  virtual bool finite() const = 0;      // the last update gave usable values
  virtual Norms floor() = 0;            // roundoff_floor() of the present state
};
using DeviceFactory = std::unique_ptr<Device> (*)(Solver<float>&);

// Returns the process exit code: 0 converged, 3 stalled, 4 diverged.
template <class T> int run_cpu(const RunOptions& o, const Case& c, const Grid& g, const Metrics& m, const Setup& su, DeviceFactory f = nullptr,
                              const std::function<void()>& spare = {});   // spare: frees what a device run does not need
extern template int run_cpu<float>(const RunOptions&, const Case&, const Grid&, const Metrics&, const Setup&, DeviceFactory, const std::function<void()>&);
extern template int run_cpu<double>(const RunOptions&, const Case&, const Grid&, const Metrics&, const Setup&, DeviceFactory, const std::function<void()>&);
