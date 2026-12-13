#ifndef ARACHNE_RNG_HPP
#define ARACHNE_RNG_HPP

#include <cmath>
#include <cstdint>

namespace arachne {
  /** SplitMix64: turns any seed (and stream ids mixed into it) into well-spread 64-bit states. **/
  inline uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
  }

  /** Derive the seed of an independent stream from a run seed and stream ids (beam, block, ...). **/
  inline uint64_t streamseed(uint64_t seed, uint64_t a, uint64_t b = 0, uint64_t c = 0) {
    return splitmix64(splitmix64(splitmix64(seed ^ splitmix64(a)) ^ b) ^ c);
  }

  /**
   * xoshiro256** generator. Small, fast, and good enough for noise filling and injection.
   * Deterministic for a given seed, so runs can be reproduced.
   */
  class Rng {
  public:
    explicit Rng(uint64_t seed = 0) { reseed(seed); }

    void reseed(uint64_t seed) {
      for (auto& s : m_s) s = seed = splitmix64(seed);
      m_cached = false;
    }

    uint64_t next() {
      const uint64_t result = rotl(m_s[1] * 5, 7) * 9;
      const uint64_t t = m_s[1] << 17;
      m_s[2] ^= m_s[0];
      m_s[3] ^= m_s[1];
      m_s[1] ^= m_s[2];
      m_s[0] ^= m_s[3];
      m_s[2] ^= t;
      m_s[3] = rotl(m_s[3], 45);
      return result;
    }

    /** Uniform deviate in [0, 1). **/
    double uniform() { return (double)(next() >> 11) * 0x1.0p-53; }

    /** Uniform deviate in (0, 1), safe to take a log of. **/
    double uniformpos() {
      double u;
      do u = uniform();
      while (u <= 0.0);
      return u;
    }

    /** Standard normal deviate (Box-Muller, both values used). **/
    double normal() {
      if (m_cached) {
        m_cached = false;
        return m_cache;
      }
      double r = std::sqrt(-2.0 * std::log(uniformpos()));
      double t = 2.0 * M_PI * uniform();
      m_cache = r * std::sin(t);
      m_cached = true;
      return r * std::cos(t);
    }

    double normal(double mean, double std) { return mean + std * normal(); }

  private:
    uint64_t m_s[4];
    double m_cache = 0.0;
    bool m_cached = false;

    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  };
}  // namespace arachne

#endif
