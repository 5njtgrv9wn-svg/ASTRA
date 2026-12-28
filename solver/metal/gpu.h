// GPU version of Solver<float> (core/solver.h): same algorithm, same cell numbering.
// The host solver supplies mesh, constants and start values and receives results; its own loops are not used.
#pragma once
#include <functional>
#include <memory>
#include <string>
#include "../core/solver.h"

class GpuSolver {
 public:
  // keep_gradients: give the gradients memory of their own instead of sharing it with the implicit step.
  explicit GpuSolver(Solver<float>& host, bool fast_math = false, bool keep_gradients = false);
  // Production handoff. Consumes the initialized host state and geometry.
  // On failure discard the host. On success the GPU owns the shared arrays.
  struct TakeHost {};
  GpuSolver(Solver<float>& host, TakeHost);
  ~GpuSolver();

  // Host to GPU. Call only while the GPU is idle.
  void upload_state();        // q
  void upload_constants();    // alpha, vortex (outside states), CFL-independent constants
  // GPU to host, GPU idle. After residual().
  void download_state();      // q of every cell
  void download_walls();      // what forces() and wall_point() read
  void download_all();        // also grad, tp, mut, src for output and roundoff_floor()

  // The host's state, geometry and eddy viscosity become the GPU's buffers, and its own copies are freed. After that the
  // host's own loops must not be used any more, and host values may only be read while the GPU is idle.
  void share_with_host();

  // These only encode; commit() starts the work, wait() blocks until it has finished.
  void residual();
  void advance(double cfl);   // without the save of the old state
  void save();                // state to go back to
  void norms_later();         // sums needed by norms()
  void commit();
  void wait();

  void restore();             // GPU idle
  Norms norms() const;        // of the last norms_later()
  Norms roundoff_floor();     // that of core/solver.cpp, of the last residual(); GPU idle, overwrites norms()
  long limited() const;       // cells cut since the last clear_counts()
  long unusable() const;      // cells with NaN, negative density or pressure; 0 = finite()
  int sweeps_used() const;    // of the last solve_mean()
  long sweeps_total() const;  // since the last clear_counts()
  double linear_error() const;
  void clear_counts();

  // For tests and measurements.
  void stage(const std::string& name, double cfl = 10);   // encodes one loop of the CPU solver
  void set_chunk(int threads);                            // > 0: dispatch that many threads at a time, one after the other
  float* data(const std::string& name, size_t* floats = nullptr);
  double gpu_seconds() const;                             // GPU time of all finished command buffers
  double bytes() const;
  std::string device_name() const;

 private:
  struct Impl;
  std::unique_ptr<Impl> p;
};
