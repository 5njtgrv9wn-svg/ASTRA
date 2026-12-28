// Case file of PLAN.md 5.5.
#pragma once
#include "json.h"
struct Case {
  std::string name, turbulence_model;
  double mach = 0, reynolds = 0, reynolds_length = 1, temperature_K = 300, alpha_deg = 0;
  bool has_target_cl = false; double target_cl = 0, target_cl_tolerance = 0.001;
  bool incompressible = false, vorticity_production = false;
  double k_over_a2 = 9e-9, mut_over_mu = 0.009;
  double area = 1, chord = 1, moment_center[3] = {0, 0, 0};
  bool half_model = false;
  // optional keys, our additions
  int limiter = -1;           // "limiter": "none" | "van_albada"; -1 = automatic by Mach
  int vortex = -1;            // "farfield_vortex": true | false;  -1 = automatic
  int flux = 0;               // "flux": "roe" | "hllc" | "ausm"
  int sa = 0;                 // turbulence.model "SA"
  bool qcr = false;           // turbulence.qcr: quadratic stress correction QCR2000
  double beta = -1;           // "beta": artificial compressibility / U_inf^2
};

// Names in the order of the numbers in physics/types.h.
static const std::vector<const char*> LIMITERS = {"none", "van_albada", "minmod", "koren", "weno3"}, FLUXES = {"roe", "hllc", "ausm"};
inline int pick(const std::vector<const char*>& names, const std::string& s, const char* what) {
  std::string all;
  for (size_t i = 0; i < names.size(); i++) { if (s == names[i]) return int(i); all += std::string(i ? ", " : "") + names[i]; }
  throw std::runtime_error(std::string(what) + " must be one of " + all + "; found \"" + s + "\"");
}
inline void set_turbulence(Case& c, const std::string& m) {
  if (m != "SSTm" && m != "SST-Vm" && m != "SA") throw std::runtime_error("the turbulence model must be \"SSTm\", \"SST-Vm\" or \"SA\", found \"" + m + "\"");
  c.turbulence_model = m; c.vorticity_production = m == "SST-Vm"; c.sa = m == "SA";
}

inline Case read_case(const std::string& path) {
  Json j = read_json(path);
  Case c;
  try {
    static const char* known[] = {"name", "mach", "reynolds", "reynolds_length", "temperature_K", "alpha_deg",
      "target_cl", "target_cl_tolerance", "force_equations", "turbulence", "reference", "half_model",
      "sections_eta", "data_files", "limiter", "flux", "farfield_vortex", "beta"};
    if (j.type != Json::Object) throw std::runtime_error("the file must hold one object");
    for (auto& kv : j.obj) {
      bool ok = false;
      for (auto k : known) ok |= kv.first == k;
      if (!ok) throw std::runtime_error("unknown key \"" + kv.first + "\"");
    }
    c.name = j.text("name");
    c.mach = j.number("mach"); c.reynolds = j.number("reynolds");
    c.reynolds_length = j.number("reynolds_length"); c.temperature_K = j.number("temperature_K");
    c.alpha_deg = j.number("alpha_deg");
    if (!(c.mach > 0)) throw std::runtime_error("mach must be positive");
    if (!(c.reynolds > 0)) throw std::runtime_error("reynolds must be positive");
    if (!(c.reynolds_length > 0)) throw std::runtime_error("reynolds_length must be positive");
    if (!(c.temperature_K > 0)) throw std::runtime_error("temperature_K must be positive");
    if (!(std::fabs(c.alpha_deg) < 90)) throw std::runtime_error("alpha_deg out of range");
    if (!j.is_null("target_cl")) {
      c.has_target_cl = true; c.target_cl = j.number("target_cl");
      if (!j.is_null("target_cl_tolerance")) c.target_cl_tolerance = j.number("target_cl_tolerance");
      if (!(c.target_cl_tolerance > 0)) throw std::runtime_error("target_cl_tolerance must be positive");
    }
    c.incompressible = c.mach < 0.3;
    if (!j.is_null("force_equations")) {
      std::string f = j.text("force_equations");
      if (f == "compressible") c.incompressible = false;
      else if (f == "incompressible") c.incompressible = true;
      else throw std::runtime_error("force_equations must be null, \"compressible\" or \"incompressible\"");
    }
    const Json& t = j.at("turbulence");
    set_turbulence(c, t.text("model"));
    if (!t.is_null("qcr")) { if (t.at("qcr").type != Json::Bool) throw std::runtime_error("turbulence.qcr must be true or false"); c.qcr = t.at("qcr").b; }
    c.k_over_a2 = t.number("k_over_a2"); c.mut_over_mu = t.number("mut_over_mu");
    if (!(c.k_over_a2 > 0 && c.mut_over_mu > 0)) throw std::runtime_error("free-stream turbulence must be positive");
    const Json& r = j.at("reference");
    c.area = r.number("area"); c.chord = r.number("chord");
    if (!(c.area > 0 && c.chord > 0)) throw std::runtime_error("reference area and chord must be positive");
    const Json& m = r.at("moment_center");
    if (m.type != Json::Array || m.arr.size() != 3) throw std::runtime_error("moment_center must hold 3 numbers");
    for (int i = 0; i < 3; i++) {
      if (m.arr[size_t(i)].type != Json::Number) throw std::runtime_error("moment_center must hold 3 numbers");
      c.moment_center[i] = m.arr[size_t(i)].num;
    }
    const Json& h = j.at("half_model");
    if (h.type != Json::Bool) throw std::runtime_error("half_model must be true or false");
    c.half_model = h.b;
    if (!j.is_null("limiter")) {
      c.limiter = pick(LIMITERS, j.text("limiter"), "limiter");
    }
    if (!j.is_null("flux")) c.flux = pick(FLUXES, j.text("flux"), "flux");
    if (!j.is_null("farfield_vortex")) {
      if (j.at("farfield_vortex").type != Json::Bool) throw std::runtime_error("farfield_vortex must be true or false");
      c.vortex = j.at("farfield_vortex").b;
    }
    if (!j.is_null("beta")) { c.beta = j.number("beta"); if (!(c.beta > 0)) throw std::runtime_error("beta must be positive"); }
  } catch (std::exception& e) { throw std::runtime_error(path + ": " + e.what()); }
  return c;
}
