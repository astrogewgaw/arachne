#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "arachne/burst.hpp"

using namespace arachne;

namespace {
  /** A reference burst made by will (tests/data/makewill.py). **/
  struct Reference {
    std::map<std::string, double> params;
    std::vector<Component> comps;
    std::vector<double> data;  // nsamp x nchan.
    int nchan = 0;
    long nsamp = 0;
  };

  Reference loadref(const std::string& name) {
    Reference ref;
    std::ifstream txt(std::string(ARACHNE_TEST_DATA) + "/" + name + ".txt");
    REQUIRE(txt.good());
    std::string line;
    while (std::getline(txt, line)) {
      std::istringstream ss(line);
      std::string key;
      ss >> key;
      if (key == "comp") {
        Component c;
        ss >> c.amplitude >> c.sigma_time >> c.sigma_freq >> c.center_freq >> c.theta >> c.offset;
        ref.comps.push_back(c);
      } else {
        double v;
        ss >> v;
        ref.params[key] = v;
      }
    }
    ref.nchan = (int)ref.params["nchan"];
    ref.nsamp = (long)ref.params["nsamp"];
    ref.data.resize((size_t)ref.nsamp * ref.nchan);
    std::ifstream bin(std::string(ARACHNE_TEST_DATA) + "/" + name + ".f64", std::ios::binary);
    REQUIRE(bin.good());
    bin.read((char*)ref.data.data(), (std::streamsize)(ref.data.size() * sizeof(double)));
    REQUIRE(bin.gcount() == (std::streamsize)(ref.data.size() * sizeof(double)));
    return ref;
  }

  std::vector<double> descending(double fh, double bw, int nchan) {
    std::vector<double> f(nchan);
    for (int c = 0; c < nchan; ++c) f[c] = fh - c * bw / nchan;
    return f;
  }

  /** Our burst on the reference's grid (samples 0 .. nsamp - 1). **/
  std::vector<double> densify(const Burst& b, long nsamp) {
    std::vector<double> out((size_t)nsamp * b.nchan(), 0.0);
    for (int c = 0; c < b.nchan(); ++c) {
      const auto& p = b.channel(c);
      for (size_t k = 0; k < p.values.size(); ++k) {
        long n = p.start + (long)k;
        if (n >= 0 && n < nsamp) out[(size_t)n * b.nchan() + c] = p.values[k];
      }
    }
    return out;
  }
}  // namespace

TEST_CASE("bursts match will's expected pulses") {
  for (const char* name : {"simple", "complex", "smeared"}) {
    Reference ref = loadref(name);
    auto& p = ref.params;
    BurstSpec spec;
    spec.name = name;
    spec.dm = p["dm"];
    spec.tau = p["tau"];
    spec.spectral_index = p["spectral_index"];
    spec.nscint = (int)p["nscint"];
    spec.phi = p["phi"];
    spec.dmsmear = p["dmsmear"] != 0;
    spec.components = ref.comps;
    spec.fluence = 1.0;
    std::vector<double> freqs = descending(p["fh"], p["bw"], ref.nchan);
    Burst burst(spec, freqs, p["tsamp"], p["origin"], p["kdm"]);

    std::vector<double> ours = densify(burst, ref.nsamp);
    double sumref = 0, sumours = 0, peak = 0;
    for (size_t k = 0; k < ours.size(); ++k) {
      sumref += ref.data[k];
      sumours += ours[k];
      peak = std::max(peak, ref.data[k]);
    }
    double worst = 0;
    for (size_t k = 0; k < ours.size(); ++k)
      worst = std::max(worst, std::fabs(ours[k] / sumours - ref.data[k] / sumref));
    CHECK_MESSAGE(worst < 1e-4 * peak / sumref, name, ": worst ", worst, " peak ", peak / sumref);

    /** Nothing of ours should fall outside will's window, beyond its own truncation. **/
    double inside = sumours, all = 0;
    for (int c = 0; c < burst.nchan(); ++c)
      for (float v : burst.channel(c).values) all += v;
    CHECK_MESSAGE(inside / all > 0.999, name);
  }
}

TEST_CASE("fluence and flux normalisations") {
  std::vector<double> freqs = descending(750.0, 200.0, 128);
  const double dt = 1.31072e-3;
  BurstSpec spec;
  spec.dm = 300.0;
  spec.components = {Component{}};
  spec.components[0].sigma_time = 2e-3;
  spec.fluence = 5.0;
  Burst a(spec, freqs, dt, 1000.25);
  CHECK(a.fluence() == doctest::Approx(5.0).epsilon(1e-6));

  /** A Gaussian of sigma s and peak S has fluence S s sqrt(2 pi). Sample averaging and the **/
  /** rounding of delays when dedispersing lower the peak a little, so allow for that.      **/
  spec.fluence = NaN;
  spec.flux = 2.0;
  Burst b(spec, freqs, dt, 1000.25);
  double expect = 2.0 * 2e-3 * std::sqrt(2 * M_PI) * 1e3;
  CHECK(b.fluence() == doctest::Approx(expect).epsilon(0.1));
  CHECK(b.fluence() >= expect);

  spec.fluence = 1.0;
  CHECK_THROWS(Burst(spec, freqs, dt, 0.0));  // Both given.
}

TEST_CASE("dispersion delays, and channel order") {
  const double dt = 1e-3, dm = 100.0;
  std::vector<double> down = descending(500.0, 100.0, 16);
  std::vector<double> up(down.rbegin(), down.rend());
  BurstSpec spec;
  spec.dm = dm;
  spec.fluence = 1.0;
  spec.components = {Component{}};
  spec.components[0].sigma_time = 1e-3;
  Burst bd(spec, down, dt, 500.0);
  Burst bu(spec, up, dt, 500.0);

  auto centroid = [](const ChannelProfile& p) {
    double s = 0, w = 0;
    for (size_t k = 0; k < p.values.size(); ++k) {
      s += p.values[k] * (p.start + (double)k);
      w += p.values[k];
    }
    return s / w;
  };
  for (int c = 0; c < 16; ++c) {
    double f = down[c];
    double delay = KDM * dm * (1 / (f * f) - 1 / (500.0 * 500.0)) / dt;
    CHECK(centroid(bd.channel(c)) == doctest::Approx(500.0 + delay).epsilon(1e-6));
    CHECK(centroid(bu.channel(15 - c)) == doctest::Approx(centroid(bd.channel(c))));
  }
  CHECK(bd.begin() < 500);
  double fl = down[15];
  CHECK(bd.end() > 500 + KDM * dm * (1 / (fl * fl) - 1 / (500.0 * 500.0)) / dt);
}

TEST_CASE("sample averaging conserves flux for widths under a sample") {
  for (double sig : {0.05, 0.3, 1.0, 4.0}) {
    for (double tau : {0.0, 0.5, 10.0}) {
      for (double smear : {0.0, 0.7, 25.0}) {
        double total = 0;
        for (int n = -200; n < 600; ++n) total += exgaussavg(n, 0.37, sig, tau, smear);
        CHECK_MESSAGE(total == doctest::Approx(sig * std::sqrt(2 * M_PI)).epsilon(1e-6),
                      "sig ", sig, " tau ", tau, " smear ", smear);
      }
    }
  }
}
