#include "gpu.h"
#import <Metal/Metal.h>
#include <map>
#include "shared.h"

static const char* kSource =
#include "kernels.inc"
;

struct GpuSolver::Impl {
  Solver<float>& s;
  size_t N;
  id<MTLDevice> dev;
  id<MTLCommandQueue> queue;
  id<MTLLibrary> lib;
  std::map<std::string, id<MTLComputePipelineState>> pso;
  id<MTLBuffer> buf[31] = {};
  size_t off[31] = {};

  id<MTLCommandBuffer> cb = nil, last = nil;
  id<MTLComputeCommandEncoder> enc = nil;
  GpuConst K{};
  std::vector<int> face_base = {0, 0, 0, 0}, row_base, line_base;
  int rows = 0, lines_total = 0, chunk = 0;
  double seconds = 0, total_bytes = 0;

  Impl(Solver<float>& host, bool fast, bool keep, bool take = false) : s(host), N(size_t(host.g.total)) {
    dev = MTLCreateSystemDefaultDevice();
    if (!dev) throw std::runtime_error("no Metal device");
    queue = [dev newCommandQueue];
    MTLCompileOptions* opt = [MTLCompileOptions new];
    opt.mathMode = fast ? MTLMathModeFast : MTLMathModeSafe;     // safe keeps the NaN checks
    NSError* err = nil;
    lib = [dev newLibraryWithSource:[NSString stringWithUTF8String:kSource] options:opt error:&err];
    if (!lib) throw std::runtime_error(std::string("Metal source: ") + err.localizedDescription.UTF8String);
    for (NSString* n in lib.functionNames) {
      id<MTLComputePipelineState> q = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:n] error:&err];
      if (!q) throw std::runtime_error(std::string(n.UTF8String) + ": " + err.localizedDescription.UTF8String);
      pso[n.UTF8String] = q;
    }
    make(B_GEO, GEO_FIELDS * 4 * N);
    float* geo = ptr<float>(B_GEO);
    auto put = [&](int field, Arr<float>& a) {
      memcpy(geo + size_t(field) * N, a.data(), 4 * N);
      if (take) a.release();
    };
    for (int e = 0; e < 3; e++) {
      for (int x = 0; x < 3; x++) { put(GEO_S + 3 * e + x, s.s[e][x]); put(GEO_D + 3 * e + x, s.d[e][x]); }
      put(GEO_W + e, s.w[e]); put(GEO_DEF + e, s.defect[e]);
    }
    put(GEO_VOL, s.vol); put(GEO_DIST, s.dist);
    make(B_Q, 7 * 4 * N);
    if (take) for (size_t v = 0; v < 7; v++) {
      memcpy(ptr<float>(B_Q) + v * N, s.q[v].data(), 4 * N);
      s.q[v].release();
    }
    // Allocate workspace only once the production handoff freed the originals.
    make(B_QOLD, 7 * 4 * N);
    make(B_DINV, 25 * 4 * N);
    if (keep) make(B_GRAD, sizeof(Grad<float>) * N); else same(B_GRAD, B_DINV, 0);
    same(B_FF, B_DINV, sizeof(Grad<float>) * N);
    make(B_RES, sizeof(GpuFlux) * N); make(B_TV, TV_FIELDS * 4 * N); make(B_MD, 3 * 4 * N); make(B_VDT, 4 * N);
    make(B_CP, 25 * 4 * N); same(B_SC, B_CP, 0); make(B_LO, 25 * 4 * N);
    make(B_DQ, 5 * 4 * N); make(B_WORK, 5 * 4 * N); make(B_X, 2 * 4 * N);
    make(B_BTYPE, N); memcpy(ptr<char>(B_BTYPE), s.btype.data(), N);
    size_t nj = s.g.ghost_dst.size(), nf = s.g.bfaces.size();
    make(B_DST, 4 * nj); make(B_SRC, 4 * nj);
    if (nj) { memcpy(ptr<int>(B_DST), s.g.ghost_dst.data(), 4 * nj); memcpy(ptr<int>(B_SRC), s.g.ghost_src.data(), 4 * nj); }
    make(B_FACE, sizeof(GpuFace) * nf); make(B_QOUT, sizeof(Prim<float>) * nf);
    size_t n = 0;
    for (int e = 0; e < 3; e++) {
      for (size_t i = 0; i < nf; i++) {
        const BFace& F = s.g.bfaces[i];
        if (F.dir == e) ptr<GpuFace>(B_FACE)[n++] = {F.cell, F.inward, F.face, F.dir, F.side, F.type, int(i)};
      }
      face_base[size_t(e) + 1] = int(n);
    }
    for (auto& B : s.g.blocks) { row_base.push_back(rows); rows += B.nj * B.nk; line_base.push_back(lines_total); lines_total += B.ni * B.nk; }
    make(B_LINE, 8 * size_t(lines_total)); make(B_PART, 8 * (size_t(lines_total) / 64 + 1)); make(B_CTL, sizeof(GpuControl));
    // Indirect dispatches of one half sweep: joins, then right side and line solve of each block, then the sums.
    std::vector<unsigned> t = {unsigned(nj + 31) / 32, 1, 1};
    for (auto& B : s.g.blocks) {
      unsigned w = unsigned((B.ni + 1) / 2 + 31) / 32, u[6] = {w, unsigned(B.nj), unsigned(B.nk), w, unsigned(B.nk), 1};
      t.insert(t.end(), u, u + 6);
    }
    for (unsigned w : {unsigned(lines_total + 63) / 64 / 32 + 1, 1u}) { t.push_back(w); t.push_back(1); t.push_back(1); }
    make(B_INDIRECT, 4 * t.size()); make(B_FULL, 4 * t.size()); memcpy(ptr<char>(B_FULL), t.data(), 4 * t.size());
    K.lines = lines_total; K.dispatches = int(t.size() / 3);
    make(B_COUNT, 8); make(B_NORM, sizeof(Vec5<float>) * size_t(rows));
  }
  void make(int b, size_t bytes) {
    buf[b] = [dev newBufferWithLength:std::max<size_t>(bytes, 16) options:MTLResourceStorageModeShared];
    if (!buf[b]) throw std::runtime_error("not enough memory for the GPU buffers");
    memset(buf[b].contents, 0, buf[b].length);
    total_bytes += double(buf[b].length);
  }
  void same(int b, int as, size_t offset) { buf[b] = buf[as]; off[b] = off[as] + offset; }
  template <class T> T* ptr(int b) const { return reinterpret_cast<T*>(static_cast<char*>(buf[b].contents) + off[b]); }

  void begin() {
    if (enc) return;
    cb = [queue commandBuffer];
    enc = [cb computeCommandEncoderWithDispatchType:MTLDispatchTypeConcurrent];
    for (int b = 2; b < 31; b++) if (buf[b]) [enc setBuffer:buf[b] offset:off[b] atIndex:NSUInteger(b)];
    [enc setBytes:&K length:sizeof K atIndex:B_CONST];
  }
  void barrier() { [enc memoryBarrierWithScope:MTLBarrierScopeBuffers]; }
  void dispatch(GpuArg a, int w, int h, int d) {
    if (w <= 0 || h <= 0 || d <= 0) return;
    if (chunk <= 0) {
      [enc setBytes:&a length:sizeof a atIndex:B_ARG];
      [enc dispatchThreads:MTLSizeMake(NSUInteger(w), NSUInteger(h), NSUInteger(d)) threadsPerThreadgroup:MTLSizeMake(32, 1, 1)];
      return;
    }
    for (int k = 0; k < d; k++) for (int j = 0; j < h; j++) for (int i = 0; i < w; i += chunk) {
      a.bi = i; a.bj = j; a.bk = k;
      [enc setBytes:&a length:sizeof a atIndex:B_ARG];
      [enc dispatchThreads:MTLSizeMake(NSUInteger(std::min(chunk, w - i)), 1, 1) threadsPerThreadgroup:MTLSizeMake(32, 1, 1)];
      barrier();
    }
  }
  void use(const char* name) { begin(); [enc setComputePipelineState:pso.at(name)]; }
  GpuArg arg(size_t b, int dir) const { const Block& B = s.g.blocks[b]; return {B.offset, B.ni, B.nj, B.nk, dir, 0, 0, 0, 0}; }
  // One thread per cell; with faces, also the last face layer of direction dir.
  void cells(const char* name, int dir = 0, bool faces = false) {
    use(name);
    for (size_t b = 0; b < s.g.blocks.size(); b++) {
      const Block& B = s.g.blocks[b];
      dispatch(arg(b, dir), B.ni + (faces && dir == 0), B.nj + (faces && dir == 1), B.nk + (faces && dir == 2));
    }
    barrier();
  }
  void lines(const char* name) {
    use(name);
    for (size_t b = 0; b < s.g.blocks.size(); b++) dispatch(arg(b, 0), s.g.blocks[b].ni, s.g.blocks[b].nk, 1);
    barrier();
  }
  void list(const char* name, int first, int count) {
    if (count <= 0) return;
    use(name);
    if (chunk <= 0) { dispatch({0, count, 0, 0, 0, 0, first, 0, 0}, count, 1, 1); barrier(); return; }
    int c = chunk;
    chunk = 0;
    for (int i = 0; i < count; i += c) { dispatch({0, count, 0, 0, 0, 0, first + i, 0, 0}, std::min(c, count - i), 1, 1); barrier(); }
    chunk = c;
  }
  // One cell of everything that forces(), wall_point(), roundoff_floor() and the output read.
  void copy_cell(size_t c) {
    const float *q = ptr<float>(B_Q), *t = ptr<float>(B_TV);
    for (size_t v = 0; v < 7; v++) s.q[v][c] = q[v * N + c];
    s.grad[c] = ptr<Grad<float>>(B_GRAD)[c];
    s.mut[c] = t[TV_MUT * N + c]; s.tp[c].mut = s.mut[c];
    s.tp[c].sigk = t[TV_SIGK * N + c]; s.tp[c].sigw = t[TV_SIGW * N + c];
    s.src[c].dk = t[TV_DK * N + c]; s.src[c].dom = t[TV_DOM * N + c];
  }
  void row_sums(const char* name);
  int joins() const { return int(s.g.ghost_dst.size()); }

  void fill_ghosts() { list("ghost_copy_q", 0, joins()); list("ghost_boundary_q", 0, face_base[3]); }
  void gradients() { cells("cell_gradients"); list("ghost_copy_grad", 0, joins()); list("ghost_boundary_grad", 0, face_base[3]); }
  void fluxes() {
    for (int e = 0; e < s.ndir; e++) {
      cells("face_flux", e, true);
      list("boundary_flux", face_base[size_t(e)], face_base[size_t(e) + 1] - face_base[size_t(e)]);
      cells("sum_fluxes", e);
    }
  }
  void time_step(double cfl) {
    begin();
    K.inv_cfl = float(1 / cfl);
    [enc setBytes:&K length:sizeof K atIndex:B_CONST];
    cells("time_step");
  }
  void jacobians() { cells("diagonal_block"); cells("line_blocks"); }
  // One of the indirect dispatches; w, h, d are the thread counts used when dispatching in chunks.
  void indirect(int n, GpuArg a, int w, int h, int d) {
    if (w <= 0) return;
    if (chunk > 0) { dispatch(a, w, h, d); return; }
    [enc setBytes:&a length:sizeof a atIndex:B_ARG];
    [enc dispatchThreadgroupsWithIndirectBuffer:buf[B_INDIRECT] indirectBufferOffset:NSUInteger(12 * n) threadsPerThreadgroup:MTLSizeMake(32, 1, 1)];
  }
  void solve_mean() {
    int nb = int(s.g.blocks.size());
    list("zero_updates", 0, int(N));
    list("sweep_begin", 0, 1);
    for (int half = 0; half < 2 * s.sweeps; half++) {
      int dir = (half & 1) + (half ? 0 : 2);
      if (half && joins()) { use("ghost_copy_dq"); indirect(0, {0, joins(), 0, 0, 0, 0, 0, 0, 0}, joins(), 1, 1); barrier(); }
      for (int part = 0; part < 2; part++) {
        use(part ? "sweep_line" : "sweep_rhs");
        for (int b = 0; b < nb; b++) {
          const Block& B = s.g.blocks[size_t(b)];
          GpuArg a = arg(size_t(b), dir);
          a.first = line_base[size_t(b)];
          indirect(1 + 2 * b + part, a, (B.ni + 1) / 2, part ? B.nk : B.nj, part ? 1 : B.nk);
        }
        barrier();
      }
      if (!(half & 1)) continue;
      use("sweep_sums"); indirect(1 + 2 * nb, {}, (lines_total + 63) / 64, 1, 1); barrier();
      use("sweep_control"); GpuArg a{}; a.dir = half / 2 + 1; indirect(2 + 2 * nb, a, 1, 1, 1); barrier();
    }
  }
  void solve_scalar() {
    list("zero_scalars", 0, int(N));
    cells("scalar_coefficients");
    lines("scalar_factor");
    for (int half = 0; half < 2 * s.sweeps; half++) {
      if (half) list("ghost_copy_x", 0, joins());
      use("scalar_sweep");
      for (size_t b = 0; b < s.g.blocks.size(); b++) dispatch(arg(b, half & 1), (s.g.blocks[b].ni + 1) / 2, s.g.blocks[b].nk, 1);
      barrier();
    }
  }
};

GpuSolver::GpuSolver(Solver<float>& host, bool fast, bool keep) : p(new Impl(host, fast, keep)) { upload_constants(); upload_state(); }
GpuSolver::GpuSolver(Solver<float>& host, TakeHost) : p(new Impl(host, false, false, true)) {
  upload_constants();
  share_with_host();
}
GpuSolver::~GpuSolver() { wait(); }

void GpuSolver::upload_constants() {
  auto& s = p->s;
  p->K.P = s.P; p->K.S = s.S; p->K.N = int(p->N); p->K.ndir = s.ndir; p->K.two_d = s.g.two_d;
  if (!s.qout.empty()) memcpy(p->ptr<char>(B_QOUT), s.qout.data(), s.qout.size() * sizeof(Prim<float>));
}
void GpuSolver::upload_state() { for (size_t v = 0; v < 7; v++) memcpy(p->ptr<float>(B_Q) + v * p->N, p->s.q[v].data(), 4 * p->N); }
void GpuSolver::download_state() { for (size_t v = 0; v < 7; v++) memcpy(p->s.q[v].data(), p->ptr<float>(B_Q) + v * p->N, 4 * p->N); }

void GpuSolver::download_walls() {
  for (auto& F : p->s.g.bfaces) if (F.type == BC_WALL) { p->copy_cell(size_t(F.cell)); p->copy_cell(size_t(F.cell - F.inward)); }
}
void GpuSolver::download_all() {
  parallel_range(p->N, [&](size_t b, size_t e) { for (size_t c = b; c < e; c++) p->copy_cell(c); });
}
void GpuSolver::share_with_host() {
  auto& s = p->s;
  float *geo = p->ptr<float>(B_GEO), *q = p->ptr<float>(B_Q);
  size_t N = p->N;
  for (size_t e = 0; e < 3; e++) {
    for (size_t x = 0; x < 3; x++) { s.s[e][x].borrow(geo + (GEO_S + 3 * e + x) * N, N); s.d[e][x].borrow(geo + (GEO_D + 3 * e + x) * N, N); }
    s.w[e].borrow(geo + (GEO_W + e) * N, N); s.defect[e].borrow(geo + (GEO_DEF + e) * N, N);
  }
  s.vol.borrow(geo + GEO_VOL * N, N); s.dist.borrow(geo + GEO_DIST * N, N);
  for (size_t v = 0; v < 7; v++) { s.q[v].borrow(q + v * N, N); s.q_old[v].release(); }
  s.mut.borrow(p->ptr<float>(B_TV) + TV_MUT * N, N);
}
void GpuSolver::residual() { p->fill_ghosts(); p->gradients(); p->fluxes(); }
void GpuSolver::advance(double cfl) {
  p->time_step(cfl); p->jacobians(); p->lines("factor_line"); p->solve_mean(); p->solve_scalar(); p->cells("update_state");
}
void GpuSolver::save() { p->list("save_state", 0, int(p->N)); }
void GpuSolver::norms_later() { p->row_sums("row_norms"); }
Norms GpuSolver::roundoff_floor() { p->row_sums("row_floor"); commit(); wait(); return norms(); }
void GpuSolver::Impl::row_sums(const char* name) {
  use(name);
  for (size_t b = 0; b < s.g.blocks.size(); b++) {
    GpuArg a = arg(b, 0); a.first = row_base[b];
    dispatch(a, s.g.blocks[b].nj, s.g.blocks[b].nk, 1);
  }
  barrier();
}
void GpuSolver::commit() {
  if (!p->enc) return;
  [p->enc endEncoding];
  [p->cb commit];
  if (p->last) wait();                // one buffer in flight; the driver keeps the order
  p->last = p->cb; p->cb = nil; p->enc = nil;
}
void GpuSolver::wait() {
  if (!p->last) return;
  [p->last waitUntilCompleted];
  if (p->last.error) throw std::runtime_error(std::string("GPU: ") + p->last.error.localizedDescription.UTF8String);
  p->seconds += p->last.GPUEndTime - p->last.GPUStartTime;
  p->last = nil;
}
void GpuSolver::restore() { memcpy(p->ptr<char>(B_Q), p->ptr<char>(B_QOLD), 28 * p->N); }
Norms GpuSolver::norms() const {
  Norms o{};
  const Vec5<float>* r = p->ptr<Vec5<float>>(B_NORM);
  for (int i = 0; i < p->rows; i++) for (int v = 0; v < 5; v++) o.r[v] += double(r[i].a[v]);
  for (double& v : o.r) v = std::sqrt(v / double(p->s.g.interior));
  return o;
}
long GpuSolver::limited() const { return p->ptr<unsigned>(B_COUNT)[0]; }
int GpuSolver::sweeps_used() const { return p->ptr<GpuControl>(B_CTL)->used; }
long GpuSolver::sweeps_total() const { return p->ptr<GpuControl>(B_CTL)->total; }
double GpuSolver::linear_error() const { return p->ptr<GpuControl>(B_CTL)->error; }
long GpuSolver::unusable() const { return p->ptr<unsigned>(B_COUNT)[1]; }
void GpuSolver::clear_counts() { p->ptr<GpuControl>(B_CTL)->total = 0; p->ptr<unsigned>(B_COUNT)[0] = p->ptr<unsigned>(B_COUNT)[1] = 0; }

void GpuSolver::stage(const std::string& n, double cfl) {
  if (n == "fill_ghosts") p->fill_ghosts();
  else if (n == "gradients") p->gradients();
  else if (n == "fluxes") p->fluxes();
  else if (n == "time_step") p->time_step(cfl);
  else if (n == "jacobians") p->jacobians();
  else if (n == "factor") p->lines("factor_line");
  else if (n == "solve_mean") p->solve_mean();
  else if (n == "solve_scalar") p->solve_scalar();
  else if (n == "update") p->cells("update_state");
  else if (n == "save") save();
  else if (n == "norms") norms_later();
  else throw std::runtime_error("no stage " + n);
}
void GpuSolver::set_chunk(int t) { p->chunk = t; }
float* GpuSolver::data(const std::string& n, size_t* floats) {
  static const std::map<std::string, std::pair<int, size_t>> m = {
    {"geo", {B_GEO, GEO_FIELDS}}, {"q", {B_Q, 7}}, {"q_old", {B_QOLD, 7}}, {"grad", {B_GRAD, 18}}, {"ff", {B_FF, 7}}, {"res", {B_RES, 7}},
    {"tv", {B_TV, TV_FIELDS}}, {"md", {B_MD, 3}}, {"vdt", {B_VDT, 1}}, {"dinv", {B_DINV, 25}}, {"cp", {B_CP, 25}}, {"lo", {B_LO, 25}},
    {"dq", {B_DQ, 5}}, {"work", {B_WORK, 5}}, {"x", {B_X, 2}}, {"line", {B_LINE, 0}}, {"sc", {B_SC, 14}}};
  auto it = m.find(n);
  if (it == m.end()) throw std::runtime_error("no array " + n);
  if (floats) *floats = it->second.second * p->N;
  return p->ptr<float>(it->second.first);
}
double GpuSolver::gpu_seconds() const { return p->seconds; }
double GpuSolver::bytes() const { return p->total_bytes; }
std::string GpuSolver::device_name() const { return p->dev.name.UTF8String; }
