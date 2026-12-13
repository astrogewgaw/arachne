#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "arachne/rfi.hpp"
#include "arachne/rng.hpp"

using namespace arachne;

namespace {
  constexpr int NS = 800;
  constexpr int NC = 256;
  constexpr double DT = 1.31072e-3;

  /** Gaussian noise quantised to int8, with negative values, and a per-channel bandpass. **/
  std::vector<int8_t> noise(uint64_t seed, double sigma = 6.0) {
    Rng rng(seed);
    std::vector<int8_t> x((size_t)NS * NC);
    for (int i = 0; i < NS; ++i)
      for (int j = 0; j < NC; ++j) {
        double mean = -10.0 + 20.0 * j / NC;
        x[(size_t)i * NC + j] = (int8_t)std::clamp(std::lround(rng.normal(mean, sigma)), -128L, 127L);
      }
    return x;
  }

  void moments(const std::vector<uint8_t>& x, double& mean, double& std) {
    double s = 0, q = 0;
    for (uint8_t v : x) {
      s += v;
      q += (double)v * v;
    }
    mean = s / x.size();
    std = std::sqrt(q / x.size() - mean * mean);
  }
}  // namespace

TEST_CASE("running median matches a brute-force median, repeated values included") {
  Rng rng(3);
  for (long w : {1L, 2L, 5L, 50L, 381L, 2000L}) {
    std::vector<double> x(800), got(800);
    for (auto& v : x) v = std::round(rng.normal() * 2);  // Lots of repeats.
    runningmedian(x.data(), got.data(), (long)x.size(), w);
    bool same = true;
    for (long i = 0; i < (long)x.size(); ++i) {
      long lo = std::max(0L, i - w / 2), hi = std::min((long)x.size() - 1, i + (w - 1) / 2);
      std::vector<double> win(x.begin() + lo, x.begin() + hi + 1);
      std::sort(win.begin(), win.end());
      size_t n = win.size();
      double med = n % 2 ? win[n / 2] : 0.5 * (win[n / 2 - 1] + win[n / 2]);
      same &= (got[i] == med);
    }
    CHECK_MESSAGE(same, "window ", w);
  }
}

TEST_CASE("signed input is read without an offset") {
  RFIConfig cfg;
  RFI rfi(cfg, NS, NC, DT);
  std::vector<int8_t> x((size_t)NS * NC, -3);
  x[5] = -128;
  x[6] = 127;
  rfi.load(x.data());
  CHECK(rfi.data()[0] == -3.0f);
  CHECK(rfi.data()[5] == -128.0f);
  CHECK(rfi.data()[6] == 127.0f);
}

TEST_CASE("the output has the configured mean and standard deviation") {
  RFIConfig cfg;
  RFI rfi(cfg, NS, NC, DT);
  std::vector<int8_t> x = noise(1);
  std::vector<uint8_t> y(x.size());
  rfi.run(x.data(), y.data(), 42);
  double mean, std;
  moments(y, mean, std);
  CHECK(mean == doctest::Approx(64.0).epsilon(0.01));
  CHECK(std == doctest::Approx(3.0).epsilon(0.03));
}

TEST_CASE("runs are reproducible for a given seed") {
  RFIConfig cfg;
  RFI rfi(cfg, NS, NC, DT);
  std::vector<int8_t> x = noise(2);
  for (int j = 0; j < NS; ++j) x[(size_t)j * NC + 7] = 0;  // A dead channel, filled with noise.
  std::vector<uint8_t> a(x.size()), b(x.size()), c(x.size());
  rfi.run(x.data(), a.data(), 1);
  rfi.run(x.data(), b.data(), 1);
  rfi.run(x.data(), c.data(), 2);
  CHECK(a == b);
  CHECK(a != c);
}

TEST_CASE("the SKF zaps bad channels and only those") {
  RFIConfig cfg;
  RFI rfi(cfg, NS, NC, DT);
  std::vector<int8_t> x = noise(4);
  /** Channel 10: dead. Channel 20: a strong sinusoid (high autocorrelation, low kurtosis). **/
  /** Channel 30: rare bright spikes (huge kurtosis and skewness). **/
  for (int i = 0; i < NS; ++i) {
    x[(size_t)i * NC + 10] = 5;
    x[(size_t)i * NC + 20] = (int8_t)std::lround(60 * std::sin(2 * M_PI * i / 40.0));
    if (i % 97 == 0) x[(size_t)i * NC + 30] = 120;
  }
  rfi.load(x.data());
  Rng rng(9);
  long nbad = rfi.skf(rng);
  const auto& w = rfi.weights();
  CHECK(w[10] == 0);
  CHECK(w[20] == 0);
  CHECK(w[30] == 0);
  CHECK(nbad <= 6);  // A few false positives at most, at 4 x IQR.

  /** The zapped channels are refilled with unit noise; good channels are normalised. **/
  double s = 0, q = 0;
  for (int i = 0; i < NS; ++i) {
    double v = rfi.data()[(size_t)i * NC + 10];
    s += v;
    q += v * v;
  }
  CHECK(std::fabs(s / NS) < 0.15);
  CHECK(q / NS == doctest::Approx(1.0).epsilon(0.15));
}

TEST_CASE("the patch filter fills zero-variance samples from the good samples") {
  RFIConfig cfg;
  cfg.patch = true;
  cfg.fill = Fill::MEAN;
  RFI rfi(cfg, NS, NC, DT);
  std::vector<int8_t> x = noise(5);
  std::fill(x.begin() + 400L * NC, x.begin() + 401L * NC, 0);  // A dropped spectrum.
  rfi.load(x.data());
  Rng rng(1);
  CHECK(rfi.patch(rng) == 3);  // The sample and its two neighbours.

  /** Mean fill: each channel's mean over the unflagged samples, not zero as in STRIPE. **/
  double mean = 0;
  for (int i = 0; i < NS; ++i)
    if (i < 399 || i > 401) mean += x[(size_t)i * NC + (NC - 1)];
  mean /= (NS - 3);
  CHECK(rfi.data()[400L * NC + (NC - 1)] == doctest::Approx(mean).epsilon(1e-5));
  CHECK(std::fabs(mean) > 5.0);
}

TEST_CASE("the baseline filter removes a slow drift") {
  RFIConfig cfg;
  RFI rfi(cfg, NS, NC, DT);
  std::vector<int8_t> x = noise(6, 4.0);
  for (int i = 0; i < NS; ++i)
    for (int j = 0; j < NC; ++j) {
      double drift = 30.0 * ((double)i / NS - 0.5);  // Slower than the 0.5 s window.
      auto& v = x[(size_t)i * NC + j];
      v = (int8_t)std::clamp(std::lround(v + drift), -128L, 127L);
    }
  rfi.load(x.data());
  Rng rng(2);
  rfi.skf(rng);
  rfi.equalize();

  auto drift = [&]() {
    /** Amplitude of the band-averaged series, smoothed over 50 samples. **/
    double lo = 1e9, hi = -1e9;
    for (int i = 0; i + 50 <= NS; i += 50) {
      double s = 0;
      for (int k = i; k < i + 50; ++k)
        for (int j = 0; j < NC; ++j) s += rfi.data()[(size_t)k * NC + j];
      s /= 50.0 * NC;
      lo = std::min(lo, s);
      hi = std::max(hi, s);
    }
    return hi - lo;
  };
  double before = drift();
  rfi.baseline();
  double after = drift();
  CHECK(before > 1.0);
  MESSAGE("drift before ", before, " after ", after);
  CHECK(after < 0.15 * before);
}

TEST_CASE("a constant block gives a constant output at the configured mean") {
  RFIConfig cfg;
  RFI rfi(cfg, NS, NC, DT);
  std::vector<int8_t> x((size_t)NS * NC, 0);
  std::vector<uint8_t> y(x.size());
  cfg.enabled = false;
  RFI plain(cfg, NS, NC, DT);
  plain.run(x.data(), y.data(), 0);
  CHECK(std::all_of(y.begin(), y.end(), [](uint8_t v) { return v == 64; }));
}
