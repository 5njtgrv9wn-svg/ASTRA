#include "run.h"
#include <chrono>
#include <cstdarg>
#include <deque>
#include <memory>
#include <sys/stat.h>

#ifndef CFD_COMMIT
#define CFD_COMMIT "unknown"
#endif

static std::string fmt(const char* f, ...) __attribute__((format(printf, 1, 2)));
static std::string fmt(const char* f, ...) {
  char b[2048]; va_list a; va_start(a, f); vsnprintf(b, sizeof b, f, a); va_end(a); return b;
}
static std::string num(double v) { return std::isfinite(v) ? fmt("%.10g", v) : "null"; }   // JSON has no NaN
static std::string jstr(const std::string& s) {
  std::string r = "\"";
  for (char c : s) { if (c == '"' || c == '\\') r += '\\'; if ((unsigned char)c < 32) r += fmt("\\u%04x", c); else r += c; }
  return r + "\"";
}
// Written under another name first, so a reader never sees half a file.
static void write_file(const std::string& path, const void* data, size_t bytes) {
  std::string tmp = path + ".tmp";
  FILE* f = fopen(tmp.c_str(), "wb");
  if (!f) throw std::runtime_error("cannot write " + path);
  bool ok = fwrite(data, 1, bytes, f) == bytes;
  ok = fclose(f) == 0 && ok;
  if (!ok || rename(tmp.c_str(), path.c_str()) != 0) throw std::runtime_error("cannot write " + path);
}
static void write_file(const std::string& path, const std::string& s) { write_file(path, s.data(), s.size()); }

struct Coef { double cl, cd, cdp, cdf, cm, cy; };

static Coef coefficients(const WallForce& w, const Case& c, double alpha, double speed) {
  double Q = 0.5 * speed * speed * c.area, ca = std::cos(alpha), sa = std::sin(alpha);
  Coef o;
  o.cdp = (w.p[0] * ca + w.p[2] * sa) / Q; o.cdf = (w.f[0] * ca + w.f[2] * sa) / Q; o.cd = o.cdp + o.cdf;
  o.cl = (-(w.p[0] + w.f[0]) * sa + (w.p[2] + w.f[2]) * ca) / Q;
  o.cy = (w.p[1] + w.f[1]) / Q;
  o.cm = (w.mp[1] + w.mf[1]) / (Q * c.chord);
  return o;
}

template <class T> struct Runner {
  const RunOptions& o; const Case& c; const Grid& g; const Metrics& m; const Setup& su;
  Solver<T> s;
  std::unique_ptr<Device> dev;                       // null: the loops of the host solver
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  std::string state = "running", reason = "";
  int iter = 0, backoffs = 0; long limited_total = 0;
  double cfl = 0, cfl_reached = 0, res_ref[5] = {}, res_now[5] = {}, floor_now[5] = {};
  Coef total{};
  bool floor_valid = false;

  Runner(const RunOptions& o_, const Case& c_, const Grid& g_, const Metrics& m_, const Setup& su_)
      : o(o_), c(c_), g(g_), m(m_), su(su_), s(c_, g_, m_, su_) { s.sweeps = o.sweeps; }
  double seconds() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }

  void write_status() {
    static const char* names[] = {"rho", "mom", "energy", "k", "omega"};
    std::string j = "{\n";
    auto add = [&](const char* k, const std::string& v) { j += fmt("  \"%s\": ", k) + v + ",\n"; };
    add("status", jstr(state)); add("reason", jstr(reason));
    add("case", jstr(c.name)); add("iterations", fmt("%d", iter)); add("time_seconds", num(seconds()));
    add("equations", c.incompressible ? "\"incompressible\"" : "\"compressible\"");
    add("turbulence", jstr(c.turbulence_model)); add("sst_a1", num(su.a1)); add("precision", jstr(o.precision)); add("device", jstr(o.device));
    add("commit", jstr(CFD_COMMIT)); add("cells", fmt("%ld", g.interior)); add("blocks", fmt("%zu", g.blocks.size()));
    add("alpha_deg", num(s.alpha * 180 / M_PI)); add("vortex_cl", num(s.vortex_cl));
    add("farfield_vortex", su.vortex ? "true" : "false"); add("limiter", jstr(LIMITERS[size_t(su.limiter)])); add("flux", jstr(FLUXES[size_t(su.flux)])); add("qcr", su.qcr > 0 ? "true" : "false");
    add("beta", c.incompressible ? num(su.beta) : "null");
    add("cfl", num(cfl)); add("cfl_backoffs", fmt("%d", backoffs)); add("limited_updates", fmt("%ld", limited_total));
    auto list = [&](const double* v, bool ok) { std::string r = "{"; for (int i = 0; i < 5; i++) r += fmt("%s\"%s\": ", i ? ", " : "", names[i]) + (ok && !(i == 2 && c.incompressible) ? num(v[i]) : "null"); return r + "}"; };
    add("residual_reference", list(res_ref, true)); add("residual", list(res_now, true));
    j += "  \"residual_roundoff_estimate\": " + list(floor_now, floor_valid) + "\n}\n";
    write_file(o.out_dir + "/status.json", j);
  }

  void restart() {
    std::string dj = o.restart_dir + "/fields.json", db = o.restart_dir + "/fields.bin";
    Json j = read_json(dj), st = read_json(o.restart_dir + "/status.json");
    const Json& bl = j.at("blocks");
    if (bl.arr.size() != g.blocks.size()) throw std::runtime_error(dj + ": different number of blocks");
    for (size_t b = 0; b < g.blocks.size(); b++) for (int d = 0; d < 3; d++)
      if (int(bl.arr[b].at("cells").arr.at(size_t(d)).num) != g.blocks[b].n(d)) throw std::runtime_error(dj + ": different block sizes");
    if (st.text("equations") != (c.incompressible ? "incompressible" : "compressible")) throw std::runtime_error(o.restart_dir + ": other equation set");
    std::string raw = read_text(db);
    if (raw.size() < size_t(g.interior) * 7 * 4) throw std::runtime_error(db + ": file too short");
    const float* p = reinterpret_cast<const float*>(raw.data());
    for (int v = 0; v < 7; v++) for (auto& B : g.blocks) for (int k = 0; k < B.nk; k++) for (int jj = 0; jj < B.nj; jj++) for (int i = 0; i < B.ni; i++)
      s.q[v][size_t(B.cell(i, jj, k))] = T(*p++);
    if (!s.finite()) throw std::runtime_error(db + ": holds values that are not usable");
    s.vortex_cl = st.number("vortex_cl");
    s.set_alpha((c.has_target_cl ? st.number("alpha_deg") : c.alpha_deg) * M_PI / 180);
    static const char* names[] = {"rho", "mom", "energy", "k", "omega"};
    for (int i = 0; i < 5; i++) if (!st.at("residual_reference").is_null(names[i])) res_ref[i] = st.at("residual_reference").number(names[i]);
  }

  void write_forces() {
    auto W = s.forces();
    std::vector<std::string> names; std::vector<WallForce> sum;
    WallForce all{};
    auto acc = [](WallForce& a, const WallForce& b) { for (int i = 0; i < 3; i++) { a.p[i] += b.p[i]; a.f[i] += b.f[i]; a.mp[i] += b.mp[i]; a.mf[i] += b.mf[i]; } };
    for (size_t i = 0; i < W.size(); i++) if (g.patches[i].type == BC_WALL) {
      size_t n = 0; while (n < names.size() && names[n] != g.patches[i].name) n++;
      if (n == names.size()) { names.push_back(g.patches[i].name); sum.push_back(WallForce{}); }
      acc(sum[n], W[i]); acc(all, W[i]);
    }
    auto one = [&](const WallForce& w) {
      Coef k = coefficients(w, c, s.alpha, su.speed);
      return "{\"cl\": " + num(k.cl) + ", \"cd\": " + num(k.cd) + ", \"cd_pressure\": " + num(k.cdp) + ", \"cd_friction\": " + num(k.cdf) +
             ", \"cy\": " + num(k.cy) + ", \"cm\": " + num(k.cm) + "}";
    };
    std::string j = "{\n  \"alpha_deg\": " + num(s.alpha * 180 / M_PI) + ",\n  \"status\": " + jstr(state) + ",\n  \"total\": " + one(all) + ",\n  \"walls\": {";
    for (size_t n = 0; n < names.size(); n++) j += std::string(n ? "," : "") + "\n    " + jstr(names[n]) + ": " + one(sum[n]);
    write_file(o.out_dir + "/forces.json", j + "\n  }\n}\n");
  }

  // fields.bin and fields.json: all that --restart needs besides status.json. One variable in memory at a time.
  void write_state() {
    std::string path = o.out_dir + "/fields.bin", tmp = path + ".tmp";
    std::unique_ptr<FILE, int (*)(FILE*)> f(fopen(tmp.c_str(), "wb"), fclose);
    std::vector<float> buf(size_t(g.interior));
    bool ok = bool(f);
    for (int v = 0; v < 8 && ok; v++) {
      size_t n = 0;
      for (auto& B : g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
        size_t a = size_t(B.cell(i, j, k)); buf[n++] = float(v < 7 ? s.q[v][a] : s.mut[a]);
      }
      ok = fwrite(buf.data(), 4, n, f.get()) == n;
    }
    ok = ok && fclose(f.release()) == 0;
    if (!ok || rename(tmp.c_str(), path.c_str()) != 0) throw std::runtime_error("cannot write " + path);
    std::string j = "{\n  \"type\": \"float32\", \"byte_order\": \"little\",\n"
      "  \"order\": \"variable, block, k, j, i (i fastest); interior cells only\",\n"
      "  \"variables\": [\"rho\", \"u\", \"v\", \"w\", \"dp\", \"k\", \"omega\", \"mut\"],\n"
      "  \"cells\": " + fmt("%ld", g.interior) + ",\n  \"blocks\": [";
    long off = 0;
    for (size_t b = 0; b < g.blocks.size(); b++) {
      const Block& B = g.blocks[b];
      j += fmt("%s\n    {\"cells\": [%d, %d, %d], \"offset\": %ld}", b ? "," : "", B.ni, B.nj, B.nk, off);
      off += long(B.ni) * B.nj * B.nk;
    }
    j += "\n  ],\n  \"units\": {\"rho_inf\": 1, \"speed\": " + num(su.speed) + ", \"p_inf\": " + num(c.incompressible ? 0 : 1 / 1.4) +
         ", \"mu_inf\": " + num(su.mu) + ", \"gamma\": 1.4, \"equations\": " + (c.incompressible ? "\"incompressible\"" : "\"compressible\"") + "}\n}\n";
    write_file(o.out_dir + "/fields.json", j);
  }

  void write_fields() {
    std::string csv = "wall_name,x,y,z,cp,cf,yplus\n";
    for (auto& F : g.bfaces) if (F.type == BC_WALL) {
      WallPoint w = s.wall_point(F);
      csv += g.patches[size_t(F.patch)].name + fmt(",%.9g,%.9g,%.9g,%.7g,%.7g,%.5g\n", w.x[0], w.x[1], w.x[2], w.cp, w.cf, w.yplus);
    }
    write_file(o.out_dir + "/surface.csv", csv);
    write_state();
    std::vector<float> buf; size_t n = 0;
    // Sensor: largest change of pressure and of velocity between neighbours, summed over directions.
    buf.assign(size_t(g.interior), 0); n = 0;
    double Q = 0.5 * su.speed * su.speed;
    for (auto& B : g.blocks) for (int k = 0; k < B.nk; k++) for (int j = 0; j < B.nj; j++) for (int i = 0; i < B.ni; i++) {
      size_t a = size_t(B.cell(i, j, k)); double t = 0;
      for (int d = 0; d < s.ndir; d++) {
        double dp = 0, dv = 0;
        for (int sd = -1; sd < 2; sd += 2) {
          size_t b = a + size_t(sd * B.stride(d));
          if (s.btype[b] >= 0) continue;
          double r = 0; for (int v = 1; v < 4; v++) { double e = double(s.q[v][b]) - double(s.q[v][a]); r += e * e; }
          dp = std::max(dp, std::fabs(double(s.q[4][b]) - double(s.q[4][a])) / Q); dv = std::max(dv, std::sqrt(r) / su.speed);
        }
        t += dp + dv;
      }
      buf[n++] = float(t);
    }
    write_file(o.out_dir + "/sensor.bin", buf.data(), buf.size() * 4);
  }

  int run(DeviceFactory factory, const std::function<void()>& spare) {
    s.initialize();
    if (!o.restart_dir.empty()) restart();
    if constexpr (std::is_same_v<T, float>) if (factory) { if (spare) spare(); dev = factory(s); dev->start(); }
    write_status();
    FILE* h = fopen((o.out_dir + "/history.csv").c_str(), "w");
    if (!h) throw std::runtime_error("cannot write history.csv");
    std::unique_ptr<FILE, int (*)(FILE*)> closer(h, fclose);
    fprintf(h, "iter,res_rho,res_mom,res_energy,res_k,res_omega,cl,cd,cd_pressure,cd_friction,cm,alpha\n");
    double cfl_max = o.cfl_max > 0 ? o.cfl_max : g.two_d ? 1000 : 200, last_mean = 0;
    cfl = std::min(5.0, cfl_max);
    const size_t W = 1000;
    struct Hist { double cl, cd, r[5]; };
    std::deque<Hist> win;
    int fails = 0, last_alpha = 0, last_cut = 0; double saved = seconds();
    for (iter = 1; iter <= o.max_iter; iter++) {
      if (!dev) s.residual();
      Norms r = dev ? dev->norms() : s.norms();
      WallForce all{};
      for (auto& w : s.forces()) for (int a = 0; a < 3; a++) { all.p[a] += w.p[a]; all.f[a] += w.f[a]; all.mp[a] += w.mp[a]; all.mf[a] += w.mf[a]; }
      total = coefficients(all, c, s.alpha, su.speed);
      bool ok = std::isfinite(total.cl + total.cd + total.cm);
      for (int v = 0; v < 5; v++) ok = ok && std::isfinite(r.r[v]);
      if (ok) {
        for (int v = 0; v < 5; v++) { res_now[v] = r.r[v]; res_ref[v] = std::max(res_ref[v], r.r[v]); }
        fprintf(h, "%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n", iter, r.r[0], r.r[1], r.r[2], r.r[3], r.r[4],
                total.cl, total.cd, total.cdp, total.cdf, total.cm, s.alpha * 180 / M_PI);
        win.push_back({total.cl, total.cd, {r.r[0], r.r[1], r.r[2], r.r[3], r.r[4]}});
        if (win.size() > W) win.pop_front();
      }
      bool report = iter == 1 || iter % 200 == 0;
      if (report) {
        printf("iter %6d  res rho %.2e mom %.2e k %.2e om %.2e  CL %.5f CD %.6f  alpha %.3f  CFL %.3g sweeps %d  %.0f s\n",
               iter, r.r[0], r.r[1], r.r[3], r.r[4], total.cl, total.cd, s.alpha * 180 / M_PI, cfl, s.sweeps_used, seconds());
        fflush(stdout); fflush(h);
        write_status();
      }
      // Convergence rule of PLAN.md section 9, checked every 50 iterations.
      if (ok && win.size() == W && iter % 50 == 0) {
        double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}, half[2][5] = {};
        for (size_t i = 0; i < W; i++) {
          double x[2] = {win[i].cl, win[i].cd};
          for (int a = 0; a < 2; a++) { lo[a] = std::min(lo[a], x[a]); hi[a] = std::max(hi[a], x[a]); }
          for (int v = 0; v < 5; v++) half[i >= W / 2][v] += win[i].r[v] / double(W / 2);
        }
        bool steady = hi[0] - lo[0] < 1e-3 && hi[1] - lo[1] < 0.5e-4;
        if (c.has_target_cl) steady = steady && std::fabs(total.cl - c.target_cl) <= c.target_cl_tolerance;
        bool down = true, at_floor = o.precision == "single";
        if (steady) {
          Norms fl = dev ? dev->floor() : s.roundoff_floor(); floor_valid = true;
          for (int v = 0; v < 5; v++) {
            floor_now[v] = fl.r[v];
            if (v == 2 && c.incompressible) continue;
            bool d = r.r[v] <= res_ref[v] * std::pow(10, -std::max(4.0, o.orders));
            down = down && d;
            bool level = half[1][v] < 1.25 * half[0][v] && half[0][v] < 1.25 * half[1][v], flat = level && r.r[v] <= 10 * fl.r[v];
            at_floor = at_floor && (d || flat);
          }
          if (down || at_floor) {
            state = "converged";
            reason = down ? fmt("all residuals fell %.1f orders and forces are steady over 1000 iterations", std::max(4.0, o.orders))
                          : "residuals are flat at the estimated single-precision floor and forces are steady over 1000 iterations";
            break;
          }
        }
        // A residual that has not fallen enough and stays level well above rounding: a cycle between a few states that too
        // large a time step keeps alive (seen at the nose at Mach 0.8, CFL 327; gone at 100). Lower the ceiling.
        if (iter - last_cut >= int(W) && cfl_max > 10) {
          // In 3-D the far wake and the forces settle many times faster at a large time step, so the ceiling stays up while
          // any residual still falls, and then goes straight to 10.
          bool level[5], any = false, falling = false;
          for (int v = 0; v < 5; v++) {
            level[v] = !(v == 2 && c.incompressible) && r.r[v] > res_ref[v] * 1e-4 && half[1][v] < 1.25 * half[0][v] && half[0][v] < 1.25 * half[1][v];
            any = any || level[v];
            falling = falling || (!(v == 2 && c.incompressible) && r.r[v] > res_ref[v] * 1e-4 && half[1][v] < 0.8 * half[0][v]);
          }
          if (any && (g.two_d || !falling)) {
            Norms fl = dev ? dev->floor() : s.roundoff_floor(); bool stuck = false;
            for (int v = 0; v < 5; v++) stuck = stuck || (level[v] && r.r[v] > 10 * fl.r[v]);
            if (stuck) { cfl_max = g.two_d ? std::max(10.0, std::min(cfl, cfl_max) / 3) : 10; cfl = std::min(cfl, cfl_max); last_cut = iter; backoffs++; }
          }
        }
      }
      if (seconds() - saved > 900) { write_state(); write_status(); fflush(h); saved = seconds(); }    // so that --restart can go on after a crash
      if (iter == o.max_iter) { state = "stalled"; reason = "iteration limit reached before the convergence rule was met"; break; }

      if (!ok) { state = "diverged"; reason = "a residual or force is not finite"; break; }
      if (std::fabs(total.cl) > 1000 || std::fabs(total.cd) > 1000) { state = "diverged"; reason = "force coefficients above 1000"; break; }
      // CFL: grow slowly; hold while many updates are cut; halve when the mean-flow residual jumps.
      double mean = r.r[0] / std::max(res_ref[0], 1e-300);
      if (iter > 20 && mean > 3 * last_mean && last_mean > 0) { cfl = std::max(cfl * 0.5, 0.5); backoffs++; }
      else if (iter > 1 && s.linear_error > 0.5) cfl = std::max(cfl * 0.9, 0.5);
      else if (iter > 20 && s.limited * 20 > g.interior) { cfl = std::max(cfl * 0.8, 0.5); }
      else if (s.limited * 1000 < g.interior && s.linear_error < 0.1) cfl = std::min(cfl * 1.03, cfl_max);
      last_mean = mean;
      if (su.vortex) s.set_vortex(s.vortex_cl + 0.1 * (total.cl - s.vortex_cl));
      if (c.has_target_cl && iter >= 300 && iter - last_alpha >= 100 && std::fabs(total.cl - c.target_cl) > 0.3 * c.target_cl_tolerance) {
        double da = 0.5 * (c.target_cl - total.cl) / 0.1;  // degrees, lift slope of about 0.1 per degree
        s.set_alpha(s.alpha + std::max(-0.5, std::min(0.5, da)) * M_PI / 180);
        last_alpha = iter;
      }
      if (dev) dev->step(cfl); else s.advance(cfl);
      limited_total += s.limited;
      cfl_reached = std::max(cfl_reached, cfl);
      if (dev ? !dev->finite() : !s.finite()) {
        if (dev) dev->back(); else s.restore(); cfl *= 0.25; backoffs++; last_mean = 0;
        if (++fails > 12) { state = "diverged"; reason = "the update is not finite even after 12 CFL reductions"; break; }
      } else if (iter % 200 == 0) fails = 0;
    }
    fflush(h);
    if (!dev) s.residual();                                // consistent ghosts and gradients for the output; a device has them
    write_forces(); write_fields(); write_status();
    printf("%s after %d iterations, %.1f s: %s\n", state.c_str(), iter, seconds(), reason.c_str());
    printf("CL %.6f  CD %.7f (pressure %.7f, friction %.7f)  CM %.6f  alpha %.4f\n", total.cl, total.cd, total.cdp, total.cdf, total.cm, s.alpha * 180 / M_PI);
    return state == "converged" ? 0 : state == "stalled" ? 3 : 4;
  }
};

template <class T> int run_cpu(const RunOptions& o, const Case& c, const Grid& g, const Metrics& m, const Setup& su, DeviceFactory f,
                              const std::function<void()>& spare) {
  return Runner<T>(o, c, g, m, su).run(f, spare);
}
template int run_cpu<float>(const RunOptions&, const Case&, const Grid&, const Metrics&, const Setup&, DeviceFactory, const std::function<void()>&);
template int run_cpu<double>(const RunOptions&, const Case&, const Grid&, const Metrics&, const Setup&, DeviceFactory, const std::function<void()>&);
