#include <doctest/doctest.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "arachne/config.hpp"

using namespace arachne;

TEST_CASE("a full configuration parses") {
  Config cfg = parseconfig(R"(
    [shm]
    telhdr = 3050
    telbuf = 3034

    [run]
    duration = 60
    threads = 4
    seed = 7
    dumpbeams = [0, 3]

    [rfi]
    patch = true
    fill = "mean"
    thresig = 3.5

    [inject]
    mode = "PC"
    tsys = 120

    [[burst]]
    name = "one"
    toffset = 12.5
    beam = 17
    offset = [2.0, -1.5]
    dm = 350
    fluence = 4.0
    width = 0.002

    [[burst]]
    t0 = "2026-12-13T10:00:00.5Z"
    ra = "05:34:31.9"
    dec = "-22:00:52"
    dm = 56.7
    flux = 1.5
    tau = 1e-3
    [[burst.component]]
    amplitude = 1.0
    sigma_time = 1e-3
    bandwidth = 50
    center_freq = 400
    [[burst.component]]
    amplitude = 0.5
    width = 2e-3
    offset = 3e-3
  )");
  CHECK(cfg.shm.telhdr == 3050);
  CHECK(cfg.shm.frbhdr == 2031);
  CHECK(cfg.run.duration == 60.0);
  CHECK(cfg.run.seed == 7);
  CHECK(cfg.run.dumpbeams == std::vector<int>{0, 3});
  CHECK(cfg.rfi.patch);
  CHECK(cfg.rfi.fill == Fill::MEAN);
  CHECK(cfg.rfi.thresig == 3.5);
  CHECK(cfg.inject.enabled);
  CHECK(cfg.inject.mode == "PC");
  CHECK(cfg.inject.tsys == 120.0);
  REQUIRE(cfg.bursts.size() == 2);

  const BurstConfig& a = cfg.bursts[0];
  CHECK(a.spec.name == "one");
  CHECK(a.spec.toffset == 12.5);
  CHECK(std::isnan(a.spec.t0));
  CHECK_FALSE(a.position.absolute);
  CHECK(a.position.beam == 17);
  CHECK(a.position.dm == -1.5);
  REQUIRE(a.spec.components.size() == 1);
  CHECK(a.spec.components[0].sigma_time == doctest::Approx(0.002 / 2.35482));

  const BurstConfig& b = cfg.bursts[1];
  CHECK(b.spec.name == "burst1");
  CHECK(b.spec.t0 == doctest::Approx(1797156000.5));
  CHECK(b.position.absolute);
  CHECK(b.position.ra == doctest::Approx((5 + 34 / 60.0 + 31.9 / 3600) * 15 * M_PI / 180));
  CHECK(b.position.dec == doctest::Approx(-(22 + 52 / 3600.0) * M_PI / 180));
  CHECK(std::isfinite(b.spec.flux));
  REQUIRE(b.spec.components.size() == 2);
  CHECK(b.spec.components[0].sigma_freq == doctest::Approx(50 / 2.35482));
  CHECK(b.spec.components[1].offset == 3e-3);
}

TEST_CASE("mistakes are caught") {
  CHECK_THROWS_WITH_AS(parseconfig("[rfi]\nthresh = 4\n"), doctest::Contains("unknown key"),
                       std::runtime_error);
  CHECK_THROWS(parseconfig("[rfi]\nfill = \"zero\"\n"));
  CHECK_THROWS(parseconfig("[run]\nthreads = 0\n"));
  CHECK_THROWS(parseconfig("[inject]\n"));  // Enabled, but no bursts.
  const char* base = "toffset = 1\nbeam = 0\ndm = 10\n";
  CHECK_NOTHROW(parseconfig(std::string("[[burst]]\n") + base + "fluence = 1\n"));
  CHECK_THROWS(parseconfig(std::string("[[burst]]\n") + base));                          // No size.
  CHECK_THROWS(parseconfig(std::string("[[burst]]\n") + base + "fluence = 1\nflux = 1\n"));
  CHECK_THROWS(parseconfig("[[burst]]\nbeam = 0\nfluence = 1\n"));                      // No time.
  CHECK_THROWS(parseconfig("[[burst]]\ntoffset = 1\nfluence = 1\n"));                   // No place.
  CHECK_THROWS(parseconfig("[[burst]]\ntoffset = 1\nra = 10\nfluence = 1\n"));          // No dec.
  CHECK_THROWS(parseconfig("[[burst]]\ntoffset = 1\nbeam = 0\nfluence = 1\nwidth = -1\n"));
  CHECK_THROWS(parseconfig("[shm\n"));  // Not TOML.
}

TEST_CASE("times and angles") {
  CHECK(parseiso("1970-01-01T00:00:00Z") == 0.0);
  CHECK(parseiso("2000-01-01T12:00:00Z") == 946728000.0);
  CHECK(parseiso("2000-01-01 12:00:01.25") == 946728001.25);
  CHECK(parseiso("2000-01-02") == 946771200.0);
  CHECK_THROWS(parseiso("yesterday"));
  CHECK(parsesexagesimal("12:00:00", true) == doctest::Approx(M_PI));
  CHECK(parsesexagesimal("-00:30:00", false) == doctest::Approx(-0.5 * M_PI / 180));
  CHECK(parsesexagesimal("45", false) == doctest::Approx(M_PI / 4));
  double tsys, gain;
  CHECK(banddefaults(650.0, tsys, gain));
  CHECK(tsys == 100.0);
  CHECK_FALSE(banddefaults(200.0, tsys, gain));
}

TEST_CASE("the example configuration and bursts parse") {
  Config cfg = loadconfig(std::string(ARACHNE_ASSETS) + "/config.toml");
  CHECK(cfg.inject.enabled);
  CHECK(cfg.bursts.size() == 2);
  CHECK(cfg.bursts[1].spec.components.size() == 2);
  CHECK(cfg.run.log == "arachne.{rank}.log");
}
