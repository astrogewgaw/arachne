#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "arachne/inject.hpp"
#include "arachne/normal.hpp"
#include "arachne/rng.hpp"

using namespace arachne;

namespace {
  int8_t quantise(double x) {
    return (int8_t)std::clamp((long)std::floor(x + 0.5), (long)LEVELMIN, (long)LEVELMAX);
  }
}  // namespace

TEST_CASE("the normal quantile inverts the CDF") {
  for (double x : {-37.0, -8.0, -3.0, -1.0, -0.2, 0.0}) {
    CHECK(nppf(ncdf(x)) == doctest::Approx(x).epsilon(1e-9));
  }
  /** Above zero, go through the upper tail: Phi(x) rounds to 1 long before x = 9. **/
  for (double x : {0.4, 1.5, 6.0}) CHECK(-nppf(nsf(x)) == doctest::Approx(x).epsilon(1e-9));
  CHECK(-nppf(nsf(9.0)) == doctest::Approx(9.0).epsilon(1e-9));
}

TEST_CASE("transition probabilities sum to one, and match the 2-bit-style closed forms") {
  for (double s : {0.0, 0.3, 1.0, 4.0}) {
    for (int n : {-128, -20, -1, 0, 3, 126, 127}) {
      double total = 0;
      for (int k = n; k <= LEVELMAX; ++k) total += transition(n, k, 1.3, 4.0, s);
      CHECK(total == doctest::Approx(1.0).epsilon(1e-9));
    }
  }
  /** No signal: nothing moves. **/
  CHECK(transition(5, 5, 0.0, 3.0, 0.0) == doctest::Approx(1.0));
  CHECK(transition(5, 6, 0.0, 3.0, 0.0) == doctest::Approx(0.0));
  /** P(n -> n) = [Phi(b_n - S) - Phi(a_n)]_+ / [Phi(b_n) - Phi(a_n)], as in derivation.tex. **/
  double mu = 0.0, sig = 2.0, s = 0.35;
  double a = (2 - 0.5) / sig, b = (2 + 0.5) / sig;
  CHECK(transition(2, 2, mu, sig, s)
        == doctest::Approx((ncdf(b - s) - ncdf(a)) / (ncdf(b) - ncdf(a))));
  /** The top level never moves; the bottom level is open to -inf. **/
  CHECK(transition(127, 127, mu, sig, 5.0) == doctest::Approx(1.0));
  double wide = 60.0;  // So that level -128 is not 60 sigma out, where Phi underflows.
  double b0 = (-128 + 0.5) / wide;
  CHECK(transition(-128, -128, mu, wide, s) == doctest::Approx(ncdf(b0 - s) / ncdf(b0)));
}

TEST_CASE("bitshift draws levels from the transition probabilities") {
  Rng rng(11);
  const double mu = 0.7, sigma = 3.0;
  const int N = 200000;
  for (double s : {0.2, 1.0, 3.0}) {
    for (int n : {-6, 0, 4}) {
      std::vector<long> counts(LEVELMAX - LEVELMIN + 1, 0);
      for (int t = 0; t < N; ++t) ++counts[bitshift((int8_t)n, mu, sigma, s, rng) - LEVELMIN];
      /** Pearson chi-squared over the levels with an expected count of at least 5. **/
      double chi2 = 0;
      int dof = -1;
      for (int k = n; k <= LEVELMAX; ++k) {
        double expect = N * transition(n, k, mu, sigma, s);
        if (expect < 5) {
          CHECK(counts[k - LEVELMIN] <= 30);
          continue;
        }
        double d = counts[k - LEVELMIN] - expect;
        chi2 += d * d / expect;
        ++dof;
      }
      /** Mean + 5 sigma of a chi-squared distribution with dof degrees of freedom. When the  **/
      /** signal moves every sample by the same number of levels, dof is 0 and chi2 ~ 0.       **/
      double df = std::max(dof, 1);
      CHECK_MESSAGE(chi2 < df + 5 * std::sqrt(2.0 * df), "s=", s, " n=", n, " chi2=", chi2,
                    " dof=", dof);
      for (int k = LEVELMIN; k < n; ++k) CHECK(counts[k - LEVELMIN] == 0);
    }
  }
}

TEST_CASE("injection shifts the mean as quantising the noise plus the signal would") {
  /** E[Q(N + S)] - E[Q(N)], computed directly, versus the same from bitshift. **/
  Rng rng(5);
  const double mu = -2.2, sigma = 2.5;
  const int N = 400000;
  for (double s : {0.1, 0.5, 2.0}) {
    double direct = 0, injected = 0;
    for (int t = 0; t < N; ++t) {
      double noise = rng.normal(mu, sigma);
      int8_t q = quantise(noise);
      direct += quantise(noise + s * sigma) - q;
      injected += bitshift(q, mu, sigma, s, rng) - q;
    }
    direct /= N;
    injected /= N;
    CHECK_MESSAGE(injected == doctest::Approx(direct).epsilon(0.01), "s=", s);
    CHECK(injected == doctest::Approx(s * sigma).epsilon(0.02));
  }
}

TEST_CASE("saturated and far-tail levels stay sane") {
  Rng rng(1);
  CHECK(bitshift(127, 0.0, 3.0, 2.0, rng) == 127);
  for (int t = 0; t < 1000; ++t) {
    int8_t k = bitshift(120, 0.0, 3.0, 1.0, rng);  // 40 sigma out.
    CHECK(k >= 120);
    CHECK(k <= 127);
    int8_t m = bitshift(-128, 0.0, 3.0, 0.5, rng);
    CHECK(m >= -128);
  }
  CHECK(bitshift(3, 0.0, 0.0, 1.0, rng) == 3);  // A dead channel is left alone.
}

TEST_CASE("chanstats recovers the location and scale of quantised Gaussian noise") {
  Rng rng(8);
  const int NS = 4000, NC = 4;
  const double mus[NC] = {0.0, -5.3, 10.25, 2.0};
  const double sigs[NC] = {1.5, 4.0, 12.0, 30.0};
  std::vector<int8_t> x((size_t)NS * NC);
  for (int i = 0; i < NS; ++i)
    for (int j = 0; j < NC; ++j) x[(size_t)i * NC + j] = quantise(rng.normal(mus[j], sigs[j]));
  std::vector<float> mu(NC), sig(NC);
  chanstats(x.data(), NS, NC, mu.data(), sig.data());
  for (int j = 0; j < NC; ++j) {
    CHECK_MESSAGE(mu[j] == doctest::Approx(mus[j]).epsilon(0).scale(sigs[j]).epsilon(0.05), j);
    CHECK_MESSAGE(sig[j] == doctest::Approx(sigs[j]).epsilon(0.06), j);
  }
  std::vector<int8_t> dead((size_t)NS, 7);
  float m, s;
  chanstats(dead.data(), NS, 1, &m, &s);
  CHECK(s == 0.0f);
}
