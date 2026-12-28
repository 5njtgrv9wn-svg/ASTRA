#include "device.h"
#include "gpu.h"

namespace {
struct GpuDevice : Device {
  Solver<float>& s;
  GpuSolver G;
  explicit GpuDevice(Solver<float>& host) : s(host), G(host, GpuSolver::TakeHost{}) {}
  void finish() {
    G.residual(); G.norms_later(); G.commit(); G.wait();
    G.download_walls();
    s.limited = G.limited(); s.linear_error = G.linear_error(); s.sweeps_used = G.sweeps_used();
  }
  void start() override { G.clear_counts(); finish(); }
  void step(double cfl) override { G.upload_constants(); G.clear_counts(); G.save(); G.advance(cfl); finish(); }
  // Keeps the count of unusable cells out of the way: it belongs to the update that was undone.
  void back() override { G.restore(); G.clear_counts(); finish(); }
  Norms norms() const override { return G.norms(); }
  bool finite() const override { return G.unusable() == 0; }
  Norms floor() override { return G.roundoff_floor(); }
};
}
std::unique_ptr<Device> make_gpu_device(Solver<float>& host) { return std::make_unique<GpuDevice>(host); }
