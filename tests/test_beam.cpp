#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "arachne/beam.hpp"

using namespace arachne;

namespace {
  constexpr double ARCSEC = M_PI / 180.0 / 3600.0;
}

TEST_CASE("beam responses match gmrtbeam") {
  std::ifstream in(std::string(ARACHNE_TEST_DATA) + "/gmrtbeam.txt");
  REQUIRE(in.good());
  unsigned mask;
  double ra0, dec0, t;
  in >> mask >> ra0 >> dec0 >> t;
  std::string mode;
  double f, l, m, l0, m0, expect;
  int count = 0;
  double worst = 0;
  while (in >> mode >> f >> l >> m >> l0 >> m0 >> expect) {
    BeamMode bm;
    REQUIRE(parsemode(mode, bm));
    BeamModel model(bm, mask, ra0, dec0);
    double got = model.response(t, l * ARCSEC, m * ARCSEC, l0 * ARCSEC, m0 * ARCSEC, f);
    /** gmrtbeam keeps PC's negative sidelobes; arachne clips them. **/
    if (bm == BeamMode::PC) expect = std::max(0.0, expect);
    worst = std::max(worst, std::fabs(got - expect));
    CHECK_MESSAGE(got == doctest::Approx(expect).epsilon(0).scale(1).epsilon(5e-3), mode, " f=", f,
                  " l=", l, " m=", m, " l0=", l0, " m0=", m0);
    ++count;
  }
  CHECK(count == 150);
  MESSAGE("worst difference from gmrtbeam: ", worst);
}

TEST_CASE("sky2lm and lm2sky are inverses") {
  double ra, dec, l, m;
  lm2sky(1.0, -0.5, 3e-3, -2e-3, ra, dec);
  sky2lm(1.0, -0.5, ra, dec, l, m);
  CHECK(l == doctest::Approx(3e-3).epsilon(1e-9));
  CHECK(m == doctest::Approx(-2e-3).epsilon(1e-9));
}

TEST_CASE("gains: a beam pointed at the source sees the primary beam only") {
  const unsigned mask = (1u << 30) - 1;
  const double ra0 = 2.0, dec0 = 0.3, t = 1765612800.0;
  BeamModel pa(BeamMode::PA, mask, ra0, dec0);
  double ras, decs;
  lm2sky(ra0, dec0, 5 * 60 * ARCSEC, 0.0, ras, decs);  // 5 arcmin from the pointing.
  std::vector<double> freqs = {550.0, 650.0, 750.0};
  std::vector<float> g;
  pa.gains(t, ras, decs, ras, decs, freqs, g);
  for (size_t c = 0; c < freqs.size(); ++c)
    CHECK(g[c] == doctest::Approx(primarybeam(5.0, freqs[c])).epsilon(1e-5));
  /** A beam 4 arcmin away sees only sidelobes, about 1/N on average, times the primary beam.  **/
  /** (Closer in, the central square's ~1.5 arcmin beam puts a (14/30)^2 pedestal under PA.)  **/
  double rab, decb;
  lm2sky(ra0, dec0, 5 * 60 * ARCSEC, 4 * 60 * ARCSEC, rab, decb);
  std::vector<double> band;
  for (double f = 550.0; f < 750.0; f += 0.5) band.push_back(f);
  pa.gains(t, ras, decs, rab, decb, band, g);
  double mean = 0;
  for (float v : g) mean += v;
  mean /= g.size();
  CHECK(mean < 2.0 / 30.0);
}

TEST_CASE("primary beam: half power at the HWHM, zero past the first null") {
  /** Band 4's HWHM is about 21 arcmin at 650 MHz (the root of the polynomial minus 1/2). **/
  double hwhm = 0;
  for (double r = 0; r < 60; r += 1e-3)
    if (primarybeam(r, 650.0) < 0.5) {
      hwhm = r;
      break;
    }
  CHECK(hwhm == doctest::Approx(21.0).epsilon(0.1));
  CHECK(primarybeam(0.0, 650.0) == doctest::Approx(1.0));
  CHECK(primarybeam(200.0, 650.0) == 0.0);
  CHECK_THROWS(primarybeam(1.0, 50.0));
}
