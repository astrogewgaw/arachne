#ifndef ARACHNE_INJECT_HPP
#define ARACHNE_INJECT_HPP

#include <cstdint>

#include "arachne/rng.hpp"

namespace arachne {
  constexpr int LEVELMIN = -128;
  constexpr int LEVELMAX = 127;

  /**
   * Robust location and scale of each channel of a signed 8-bit block (nsamp x nchan), in counts.
   *
   * The location is the median and the scale is half the 15.87 to 84.13 percentile range, both
   * read off each channel's histogram with every level spread evenly over [n - 1/2, n + 1/2], so
   * that they are not stuck to whole counts. A channel with fewer than two distinct levels gets
   * sigma = 0, which means "do not inject here".
   */
  void chanstats(const int8_t* data, int nsamp, int nchan, float* mu, float* sigma);

  /**
   * Inject a signal into one quantised sample: the bit-shift method of derivation.tex, for signed
   * 8-bit data with level n covering [n - 1/2, n + 1/2] counts (so the level spacing l sigma is one
   * count), and levels -128 and 127 reaching out to -inf and +inf.
   *
   * Equivalent to drawing the new level from P(n -> n + m), but O(1): the latent noise is drawn
   * from the Gaussian N(mu, sigma) truncated to level n, the signal is added, and the result is
   * quantised again. The signal s is in units of sigma, and must be non-negative.
   */
  int8_t bitshift(int8_t level, double mu, double sigma, double s, Rng& rng);

  /**
   * The probability P(n -> k) that injecting a signal s (units of sigma) moves a sample from level
   * n to level k, from the closed-form expressions of derivation.tex. For tests.
   */
  double transition(int n, int k, double mu, double sigma, double s);
}  // namespace arachne

#endif
