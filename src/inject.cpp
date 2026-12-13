#include "arachne/inject.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "arachne/normal.hpp"

namespace arachne {
  namespace {
    constexpr int NLEVELS = LEVELMAX - LEVELMIN + 1;
    constexpr double INF = std::numeric_limits<double>::infinity();

    /** The p-quantile of a histogram, with each level spread evenly over its unit-wide bin. **/
    double quantile(const int* hist, long total, double p) {
      double target = p * (double)total;
      long below = 0;
      for (int b = 0; b < NLEVELS; ++b) {
        if (hist[b] > 0 && below + hist[b] >= target) {
          double frac = (target - below) / hist[b];
          return (LEVELMIN + b) - 0.5 + frac;
        }
        below += hist[b];
      }
      return LEVELMAX + 0.5;
    }

    /** Lower and upper edges of level n, in units of sigma from mu. **/
    double loedge(int n, double mu, double sigma) {
      return n <= LEVELMIN ? -INF : (n - 0.5 - mu) / sigma;
    }
    double hiedge(int n, double mu, double sigma) {
      return n >= LEVELMAX ? INF : (n + 0.5 - mu) / sigma;
    }
  }  // namespace

  void chanstats(const int8_t* data, int nsamp, int nchan, float* mu, float* sigma) {
    std::vector<int> hist((size_t)nchan * NLEVELS, 0);
    for (int i = 0; i < nsamp; ++i) {
      const int8_t* row = data + (size_t)i * nchan;
      for (int j = 0; j < nchan; ++j) ++hist[(size_t)j * NLEVELS + (row[j] - LEVELMIN)];
    }
    for (int j = 0; j < nchan; ++j) {
      const int* h = &hist[(size_t)j * NLEVELS];
      int distinct = 0;
      for (int b = 0; b < NLEVELS; ++b) distinct += h[b] > 0;
      mu[j] = (float)quantile(h, nsamp, 0.5);
      if (distinct < 2) {
        sigma[j] = 0.0f;
        continue;
      }
      double lo = quantile(h, nsamp, ncdf(-1.0));
      double hi = quantile(h, nsamp, ncdf(+1.0));
      sigma[j] = (float)(0.5 * (hi - lo));
    }
  }

  int8_t bitshift(int8_t level, double mu, double sigma, double s, Rng& rng) {
    if (!(s > 0.0) || !(sigma > 0.0)) return level;
    const int n = level;
    double lo = loedge(n, mu, sigma);
    double hi = hiedge(n, mu, sigma);

    /** Draw the latent noise z (units of sigma) from the unit Gaussian truncated to [lo, hi]. **/
    double z;
    double u = rng.uniform();
    if (lo >= 0.0) {
      /** Upper tail: work with Q = 1 - Phi, so that far-out levels keep their precision. **/
      double qa = nsf(hi), qb = nsf(lo);
      z = (qb > qa) ? -nppf(qa + (qb - qa) * u) : lo;
    } else if (hi <= 0.0) {
      double pa = ncdf(lo), pb = ncdf(hi);
      z = (pb > pa) ? nppf(pa + (pb - pa) * u) : hi;
    } else {
      double pa = ncdf(lo), pb = ncdf(hi);
      z = nppf(pa + (pb - pa) * u);
    }
    z = std::clamp(z, lo, hi);

    /** Add the signal and quantise again. The signal never lowers a sample. **/
    double x = mu + sigma * (z + s);
    long k = (long)std::floor(x + 0.5);
    k = std::clamp(k, (long)n, (long)LEVELMAX);
    return (int8_t)k;
  }

  double transition(int n, int k, double mu, double sigma, double s) {
    if (k < n) return 0.0;
    double an = loedge(n, mu, sigma), bn = hiedge(n, mu, sigma);
    double ak = loedge(k, mu, sigma), bk = hiedge(k, mu, sigma);
    double denom = ncdf(bn) - ncdf(an);
    if (!(denom > 0.0)) return k == n ? 1.0 : 0.0;
    double num = ncdf(std::min(bk - s, bn)) - ncdf(std::max(ak - s, an));
    return std::max(0.0, num) / denom;
  }
}  // namespace arachne
