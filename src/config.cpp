#include "arachne/config.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <sstream>
#include <stdexcept>
#include <toml++/toml.hpp>

namespace arachne {
  namespace {
    namespace fs = std::filesystem;

    [[noreturn]] void fail(const std::string& where, const std::string& what) {
      throw std::runtime_error("config: " + where + ": " + what);
    }

    /** Refuse keys we don't know, so that typos don't pass silently. **/
    void checkkeys(const toml::table& tbl, std::initializer_list<const char*> keys,
                   const std::string& where) {
      for (const auto& [key, _] : tbl) {
        bool known = std::any_of(keys.begin(), keys.end(),
                                 [&](const char* k) { return key.str() == k; });
        if (!known) fail(where, "unknown key '" + std::string(key.str()) + "'");
      }
    }

    double getnum(const toml::table& tbl, const char* key, double fallback, const std::string& where) {
      const toml::node* node = tbl.get(key);
      if (node == nullptr) return fallback;
      if (auto v = node->value<double>()) return *v;
      fail(where, std::string("'") + key + "' must be a number");
    }

    int getint(const toml::table& tbl, const char* key, int fallback, const std::string& where) {
      const toml::node* node = tbl.get(key);
      if (node == nullptr) return fallback;
      if (auto v = node->value<int64_t>()) return (int)*v;
      fail(where, std::string("'") + key + "' must be an integer");
    }

    bool getbool(const toml::table& tbl, const char* key, bool fallback, const std::string& where) {
      const toml::node* node = tbl.get(key);
      if (node == nullptr) return fallback;
      if (auto v = node->value<bool>()) return *v;
      fail(where, std::string("'") + key + "' must be true or false");
    }

    std::string getstr(const toml::table& tbl, const char* key, const std::string& fallback,
                       const std::string& where) {
      const toml::node* node = tbl.get(key);
      if (node == nullptr) return fallback;
      if (auto v = node->value<std::string>()) return *v;
      fail(where, std::string("'") + key + "' must be a string");
    }

    const toml::table* subtable(const toml::table& tbl, const char* key) {
      const toml::node* node = tbl.get(key);
      if (node == nullptr) return nullptr;
      if (!node->is_table()) fail(key, "must be a table");
      return node->as_table();
    }

    /** An angle: a sexagesimal string, or a number in degrees. **/
    double getangle(const toml::table& tbl, const char* key, bool hours, const std::string& where) {
      const toml::node* node = tbl.get(key);
      if (auto s = node->value<std::string>()) return parsesexagesimal(*s, hours);
      if (auto v = node->value<double>()) return *v * M_PI / 180.0;
      fail(where, std::string("'") + key + "' must be a sexagesimal string or degrees");
    }

    constexpr double FWHM = 2.3548200450309493;  // FWHM / sigma of a Gaussian.

    Component parsecomponent(const toml::table& tbl, const std::string& where) {
      checkkeys(tbl,
                {"amplitude", "sigma_time", "width", "sigma_freq", "bandwidth", "center_freq",
                 "theta", "offset"},
                where);
      Component c;
      c.amplitude = getnum(tbl, "amplitude", 1.0, where);
      if (tbl.contains("width") && tbl.contains("sigma_time"))
        fail(where, "give either width (FWHM) or sigma_time, not both");
      if (tbl.contains("bandwidth") && tbl.contains("sigma_freq"))
        fail(where, "give either bandwidth (FWHM) or sigma_freq, not both");
      c.sigma_time = tbl.contains("width") ? getnum(tbl, "width", 0, where) / FWHM
                                           : getnum(tbl, "sigma_time", c.sigma_time, where);
      c.sigma_freq = tbl.contains("bandwidth") ? getnum(tbl, "bandwidth", 0, where) / FWHM
                                               : getnum(tbl, "sigma_freq", c.sigma_freq, where);
      c.center_freq = getnum(tbl, "center_freq", NaN, where);
      c.theta = getnum(tbl, "theta", 0.0, where);
      c.offset = getnum(tbl, "offset", 0.0, where);
      return c;
    }

    BurstConfig parseburst(const toml::table& tbl, int index) {
      std::string where = "burst " + std::to_string(index);
      checkkeys(tbl,
                {"name", "t0", "mjd", "toffset", "ra", "dec", "beam", "offset", "dm", "fluence",
                 "flux", "width", "tau", "tau_ref_freq", "scatter_index", "spectral_index",
                 "nscint", "phi", "dmsmear", "component"},
                where);
      BurstConfig b;
      BurstSpec& s = b.spec;
      s.name = getstr(tbl, "name", "burst" + std::to_string(index), where);
      where = "burst '" + s.name + "'";

      /** When. **/
      int ntimes = tbl.contains("t0") + tbl.contains("mjd") + tbl.contains("toffset");
      if (ntimes != 1) fail(where, "give exactly one of t0, mjd or toffset");
      if (tbl.contains("t0")) {
        if (auto iso = tbl.get("t0")->value<std::string>()) s.t0 = parseiso(*iso);
        else s.t0 = getnum(tbl, "t0", NaN, where);
      }
      if (tbl.contains("mjd")) s.t0 = (getnum(tbl, "mjd", NaN, where) - 40587.0) * 86400.0;
      if (tbl.contains("toffset")) s.toffset = getnum(tbl, "toffset", NaN, where);

      /** Where. **/
      bool sky = tbl.contains("ra") || tbl.contains("dec");
      bool rel = tbl.contains("beam") || tbl.contains("offset");
      if (sky == rel) fail(where, "give either ra and dec, or beam (and an offset)");
      if (sky) {
        if (!(tbl.contains("ra") && tbl.contains("dec"))) fail(where, "give both ra and dec");
        b.position.absolute = true;
        b.position.ra = getangle(tbl, "ra", true, where);
        b.position.dec = getangle(tbl, "dec", false, where);
      } else {
        if (!tbl.contains("beam")) fail(where, "an offset needs a beam");
        b.position.beam = getint(tbl, "beam", -1, where);
        if (b.position.beam < 0) fail(where, "beam must be non-negative");
        if (const toml::node* off = tbl.get("offset")) {
          const toml::array* arr = off->as_array();
          if (arr == nullptr || arr->size() != 2 || !(*arr)[0].value<double>()
              || !(*arr)[1].value<double>())
            fail(where, "offset must be [dl, dm] in arcsec");
          b.position.dl = *(*arr)[0].value<double>();
          b.position.dm = *(*arr)[1].value<double>();
        }
      }

      /** What. **/
      s.dm = getnum(tbl, "dm", 0.0, where);
      s.fluence = getnum(tbl, "fluence", NaN, where);
      s.flux = getnum(tbl, "flux", NaN, where);
      if (std::isfinite(s.fluence) == std::isfinite(s.flux))
        fail(where, "give exactly one of fluence (Jy ms) or flux (Jy)");
      s.tau = getnum(tbl, "tau", 0.0, where);
      s.tau_ref_freq = getnum(tbl, "tau_ref_freq", NaN, where);
      s.scatter_index = getnum(tbl, "scatter_index", -4.0, where);
      s.spectral_index = getnum(tbl, "spectral_index", 0.0, where);
      s.nscint = getint(tbl, "nscint", 0, where);
      s.phi = getnum(tbl, "phi", 0.0, where);
      s.dmsmear = getbool(tbl, "dmsmear", false, where);
      if (const toml::node* comps = tbl.get("component")) {
        if (tbl.contains("width")) fail(where, "give either width or components, not both");
        const toml::array* arr = comps->as_array();
        if (arr == nullptr) fail(where, "component must be an array of tables ([[burst.component]])");
        int k = 0;
        for (const auto& node : *arr) {
          if (!node.is_table()) fail(where, "each component must be a table");
          s.components.push_back(
              parsecomponent(*node.as_table(), where + ", component " + std::to_string(k++)));
        }
      } else {
        Component c;
        c.sigma_time = getnum(tbl, "width", 1e-3 * FWHM, where) / FWHM;
        s.components.push_back(c);
      }
      for (const auto& c : s.components)
        if (!(c.sigma_time > 0) || !(c.sigma_freq > 0)) fail(where, "widths must be positive");
      return b;
    }

    std::vector<BurstConfig> parsebursts(const toml::table& root) {
      std::vector<BurstConfig> bursts;
      const toml::node* node = root.get("burst");
      if (node == nullptr) return bursts;
      const toml::array* arr = node->as_array();
      if (arr == nullptr) fail("burst", "must be an array of tables ([[burst]])");
      int index = 0;
      for (const auto& b : *arr) {
        if (!b.is_table()) fail("burst", "each burst must be a table");
        bursts.push_back(parseburst(*b.as_table(), index++));
      }
      return bursts;
    }

    toml::table parsetoml(const std::string& text, const std::string& source) {
      try {
        return toml::parse(text, source);
      } catch (const toml::parse_error& err) {
        std::ostringstream ss;
        ss << err;
        throw std::runtime_error("config: " + ss.str());
      }
    }

    std::string readfile(const std::string& path) {
      std::ifstream in(path);
      if (!in) throw std::runtime_error("config: cannot read " + path);
      std::ostringstream ss;
      ss << in.rdbuf();
      return ss.str();
    }
  }  // namespace

  double parseiso(const std::string& text) {
    int y, mo, d, h = 0, mi = 0;
    double sec = 0.0;
    char tail[8] = {0};
    int n = std::sscanf(text.c_str(), "%d-%d-%d%*[T ]%d:%d:%lf%7s", &y, &mo, &d, &h, &mi, &sec, tail);
    if (n < 3 || (n > 3 && n < 6) || (n == 7 && std::string(tail) != "Z"))
      throw std::runtime_error("config: cannot parse time '" + text + "' (use 2026-12-13T10:00:00Z)");
    std::tm tm{};
    tm.tm_year = y - 1900;
    tm.tm_mon = mo - 1;
    tm.tm_mday = d;
    tm.tm_hour = h;
    tm.tm_min = mi;
    return (double)timegm(&tm) + sec;
  }

  double parsesexagesimal(const std::string& text, bool hours) {
    std::string s = text;
    bool negative = false;
    size_t start = s.find_first_not_of(" \t");
    if (start == std::string::npos) throw std::runtime_error("config: empty angle");
    if (s[start] == '-' || s[start] == '+') {
      negative = s[start] == '-';
      ++start;
    }
    double parts[3] = {0, 0, 0};
    int n = std::sscanf(s.c_str() + start, "%lf:%lf:%lf", &parts[0], &parts[1], &parts[2]);
    if (n < 1) throw std::runtime_error("config: cannot parse angle '" + text + "'");
    double value = parts[0] + parts[1] / 60.0 + parts[2] / 3600.0;
    if (negative) value = -value;
    return value * (hours ? 15.0 : 1.0) * M_PI / 180.0;
  }

  bool banddefaults(double fmhz, double& tsys, double& gain) {
    /** From arachne's original C version. Band 2 has no default: give it in the config. **/
    if (fmhz >= 250.0 && fmhz < 500.0) {
      tsys = 165.0;
      gain = 0.38;
    } else if (fmhz >= 550.0 && fmhz < 850.0) {
      tsys = 100.0;
      gain = 0.32;
    } else if (fmhz >= 1000.0 && fmhz < 1460.0) {
      tsys = 75.0;
      gain = 0.22;
    } else {
      return false;
    }
    return true;
  }

  std::vector<BurstConfig> loadbursts(const std::string& path) {
    toml::table root = parsetoml(readfile(path), path);
    checkkeys(root, {"burst"}, path);
    return parsebursts(root);
  }

  Config parseconfig(const std::string& text, const std::string& base) {
    toml::table root = parsetoml(text, "config");
    checkkeys(root, {"shm", "run", "rfi", "inject", "burst"}, "top level");
    Config cfg;

    if (const toml::table* t = subtable(root, "shm")) {
      checkkeys(*t, {"telhdr", "telbuf", "frbhdr", "frbbuf"}, "shm");
      cfg.shm.telhdr = getint(*t, "telhdr", cfg.shm.telhdr, "shm");
      cfg.shm.telbuf = getint(*t, "telbuf", cfg.shm.telbuf, "shm");
      cfg.shm.frbhdr = getint(*t, "frbhdr", cfg.shm.frbhdr, "shm");
      cfg.shm.frbbuf = getint(*t, "frbbuf", cfg.shm.frbbuf, "shm");
    }

    if (const toml::table* t = subtable(root, "run")) {
      checkkeys(*t, {"duration", "threads", "seed", "log", "verbose", "dump", "dumpbeams"}, "run");
      cfg.run.duration = getnum(*t, "duration", cfg.run.duration, "run");
      cfg.run.threads = getint(*t, "threads", cfg.run.threads, "run");
      int64_t seed = t->get("seed") ? t->get("seed")->value<int64_t>().value_or(-1) : 0;
      if (seed < 0) fail("run", "seed must be a non-negative integer");
      cfg.run.seed = (uint64_t)seed;
      cfg.run.log = getstr(*t, "log", cfg.run.log, "run");
      cfg.run.verbose = getbool(*t, "verbose", cfg.run.verbose, "run");
      cfg.run.dump = getstr(*t, "dump", cfg.run.dump, "run");
      if (const toml::node* beams = t->get("dumpbeams")) {
        const toml::array* arr = beams->as_array();
        if (arr == nullptr) fail("run", "dumpbeams must be an array of beam indices");
        for (const auto& v : *arr) {
          auto b = v.value<int64_t>();
          if (!b || *b < 0) fail("run", "dumpbeams must hold non-negative integers");
          cfg.run.dumpbeams.push_back((int)*b);
        }
      }
      if (cfg.run.threads < 1) fail("run", "threads must be at least 1");
    }

    if (const toml::table* t = subtable(root, "rfi")) {
      checkkeys(*t, {"enabled", "patch", "fill", "thresig", "width", "outmean", "outstd"}, "rfi");
      cfg.rfi.enabled = getbool(*t, "enabled", cfg.rfi.enabled, "rfi");
      cfg.rfi.patch = getbool(*t, "patch", cfg.rfi.patch, "rfi");
      std::string fill = getstr(*t, "fill", "rand", "rfi");
      if (fill == "rand") cfg.rfi.fill = Fill::RAND;
      else if (fill == "mean") cfg.rfi.fill = Fill::MEAN;
      else fail("rfi", "fill must be 'rand' or 'mean'");
      cfg.rfi.thresig = getnum(*t, "thresig", cfg.rfi.thresig, "rfi");
      cfg.rfi.width = getnum(*t, "width", cfg.rfi.width, "rfi");
      cfg.rfi.outmean = getnum(*t, "outmean", cfg.rfi.outmean, "rfi");
      cfg.rfi.outstd = getnum(*t, "outstd", cfg.rfi.outstd, "rfi");
      if (!(cfg.rfi.outstd > 0)) fail("rfi", "outstd must be positive");
    }

    std::string burstfile;
    if (const toml::table* t = subtable(root, "inject")) {
      checkkeys(*t,
                {"enabled", "bursts", "truth", "mode", "gmin", "regain", "lookahead", "npol",
                 "tsys", "gain"},
                "inject");
      InjectConfig& inj = cfg.inject;
      inj.enabled = getbool(*t, "enabled", true, "inject");
      burstfile = getstr(*t, "bursts", "", "inject");
      inj.truth = getstr(*t, "truth", inj.truth, "inject");
      inj.mode = getstr(*t, "mode", inj.mode, "inject");
      inj.gmin = getnum(*t, "gmin", inj.gmin, "inject");
      inj.regain = getint(*t, "regain", inj.regain, "inject");
      inj.lookahead = getnum(*t, "lookahead", inj.lookahead, "inject");
      inj.npol = getint(*t, "npol", inj.npol, "inject");
      inj.tsys = getnum(*t, "tsys", inj.tsys, "inject");
      inj.gain = getnum(*t, "gain", inj.gain, "inject");
      if (inj.mode != "auto" && inj.mode != "IA" && inj.mode != "PA" && inj.mode != "PC")
        fail("inject", "mode must be auto, IA, PA or PC");
      if (inj.regain < 1) fail("inject", "regain must be at least 1");
      if (inj.npol < 1 || inj.npol > 2) fail("inject", "npol must be 1 or 2");
    }

    cfg.bursts = parsebursts(root);
    if (!burstfile.empty()) {
      fs::path p(burstfile);
      if (p.is_relative()) p = fs::path(base) / p;
      auto more = loadbursts(p.string());
      cfg.bursts.insert(cfg.bursts.end(), more.begin(), more.end());
    }
    if (cfg.inject.enabled && cfg.bursts.empty() && subtable(root, "inject"))
      fail("inject", "injection is enabled but no bursts were given");
    return cfg;
  }

  Config loadconfig(const std::string& path) {
    fs::path p(path);
    return parseconfig(readfile(path), p.has_parent_path() ? p.parent_path().string() : ".");
  }
}  // namespace arachne
