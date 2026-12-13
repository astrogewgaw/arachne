#include "arachne/burst.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <stdexcept>

#include "arachne/normal.hpp"

namespace arachne {
  namespace {
    constexpr double INF = std::numeric_limits<double>::infinity();
    constexpr double SQRT2PI = 2.5066282746310002;
    constexpr double SCATTERTAIL = 15.0;  // Scattering tail kept, in units of tau (will's value).
    constexpr double NSIGMA = 7.0;        // Gaussian kept, in sigmas either side.
    constexpr long MAXWINDOW = 1L << 24;  // Longest profile allowed in one channel (samples).

    /** Scaled complementary error function, exp(x^2) erfc(x), without overflow. **/
    double erfcx(double x) {
      if (x < 0.0) return 2.0 * std::exp(x * x) - erfcx(-x);
      if (x < 25.0) return std::exp(x * x) * std::erfc(x);
      /** Asymptotic series: erfc(x) ~ exp(-x^2) / (x sqrt(pi)) (1 - 1/2x^2 + 3/4x^4 - ...). **/
      double ix2 = 1.0 / (x * x);
      return (1.0 - 0.5 * ix2 * (1.0 - 1.5 * ix2 * (1.0 - 2.5 * ix2))) / (x * std::sqrt(M_PI));
    }

    /**
     * CDF of a unit Gaussian convolved with an exponential tail of scale 1/r (in sigmas):
     * Phi(z) - exp(r^2/2 - r z) Phi(z - r). Port of will's _exgauss_cdf.
     */
    double exgausscdf(double z, double r) {
      if (std::isinf(r)) return ncdf(z);
      double x = (r - z) / M_SQRT2;
      double gauss = std::exp(-0.5 * z * z);
      if (x >= 0.0) return ncdf(z) - 0.5 * gauss * erfcx(x);
      return ncdf(z) - (std::exp(r * (0.5 * r - z)) - 0.5 * gauss * erfcx(-x));
    }

    /** The part of z Phi(z) + phi(z) that decays in both tails. **/
    double decaying(double z) {
      double a = std::fabs(z);
      return std::exp(-0.5 * z * z) / SQRT2PI - a * ncdf(-a);
    }

    /** A(za) - A(zb) - A(zc) + A(zd), A the antiderivative of exgausscdf. From will. **/
    double antiderivsum(double za, double zb, double zc, double zd, double r) {
      double linear = 0.0;
      if (!(zd >= 0.0 || za <= 0.0))
        linear = std::max(za, 0.0) - std::max(zb, 0.0) - std::max(zc, 0.0) + std::max(zd, 0.0);
      double result = linear + decaying(za) - decaying(zb) - decaying(zc) + decaying(zd);
      if (!std::isinf(r)) {
        double tail = exgausscdf(za, r) - exgausscdf(zb, r) - exgausscdf(zc, r) + exgausscdf(zd, r);
        result -= tail / r;
      }
      return result;
    }

    double median(std::vector<double> v) {
      std::sort(v.begin(), v.end());
      size_t n = v.size();
      return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
    }

    /** A component as it falls in one channel: a 1D Gaussian in time. **/
    struct Slice {
      double amplitude;
      double centre;  // Samples, on the absolute grid.
      double sigma;   // Samples.
    };
  }  // namespace

  double exgaussavg(double n, double mu, double sig, double tau, double smear) {
    double r = tau > 0.0 ? sig / tau : INF;
    double zu = (n + 0.5 - mu) / sig;
    double zl = (n - 0.5 - mu) / sig;
    double sum;
    double half = smear / (2.0 * sig);
    if (half > 1e-4) {
      sum = antiderivsum(zu + half, zu - half, zl + half, zl - half, r) / (2.0 * half);
    } else if (std::isinf(r) && zl > 0.0) {
      sum = nsf(zl) - nsf(zu);  // Upper tail: avoid 1 - 1.
    } else {
      sum = exgausscdf(zu, r) - exgausscdf(zl, r);
    }
    return sig * SQRT2PI * std::max(sum, 0.0);
  }

  Burst::Burst(const BurstSpec& spec, const std::vector<double>& freqs, double dt, double p0,
               double kdm)
      : m_spec(spec), m_dt(dt) {
    const int nchan = (int)freqs.size();
    if (nchan < 1) throw std::invalid_argument("A burst needs at least one channel.");
    if (!(dt > 0.0)) throw std::invalid_argument("The sampling time must be positive.");
    if (std::isfinite(spec.fluence) == std::isfinite(spec.flux))
      throw std::invalid_argument("Give a burst either a fluence or a flux, not both: " + spec.name);
    if (spec.tau < 0.0) throw std::invalid_argument("Scattering times must be non-negative.");

    const double fmax = *std::max_element(freqs.begin(), freqs.end());
    const double fmin = *std::min_element(freqs.begin(), freqs.end());
    const double dfabs = nchan > 1 ? std::fabs(freqs[1] - freqs[0]) : 1.0;

    std::vector<Component> comps = spec.components;
    if (comps.empty()) comps.emplace_back();
    std::vector<double> centres;
    for (auto& comp : comps) {
      if (std::isnan(comp.center_freq)) comp.center_freq = 0.5 * (fmax + fmin);
      if (!(comp.sigma_time > 0.0) || !(comp.sigma_freq > 0.0))
        throw std::invalid_argument("Component widths must be positive: " + spec.name);
      centres.push_back(comp.center_freq);
    }
    const double fref = median(centres);
    const double tauref = std::isnan(spec.tau_ref_freq) ? freqs[nchan / 2] : spec.tau_ref_freq;

    /** Each component's 2D Gaussian coefficients, as in will's skewed_gauss. **/
    struct Coeffs {
      double amp, xmu, ymu, a, b, c;
    };
    std::vector<Coeffs> coeffs;
    for (const auto& comp : comps) {
      double xsig = comp.sigma_freq / dfabs;
      double ysig = comp.sigma_time / dt;
      double cos2 = std::cos(comp.theta) * std::cos(comp.theta);
      double sin2 = std::sin(comp.theta) * std::sin(comp.theta);
      double sin2t = std::sin(2.0 * comp.theta);
      double a = 0.5 * (cos2 / (xsig * xsig) + sin2 / (ysig * ysig));
      double b = 0.5 * (sin2t / (xsig * xsig) - sin2t / (ysig * ysig));
      double c = 0.5 * (sin2 / (xsig * xsig) + cos2 / (ysig * ysig));
      coeffs.push_back({comp.amplitude, (comp.center_freq - fmin) / dfabs,
                        p0 + comp.offset / dt, a, b, c});
    }

    /** Build each channel's profile, in arbitrary units for now. **/
    m_chans.resize(nchan);
    std::vector<Slice> slices;
    std::vector<double> raw;
    std::vector<std::vector<double>> rawchans(nchan);
    for (int ch = 0; ch < nchan; ++ch) {
      const double f = freqs[ch];
      const double x = (f - fmin) / dfabs;
      const double delay = kdm * spec.dm * (1.0 / (f * f) - 1.0 / (fmax * fmax)) / dt;
      const double tau = spec.tau > 0.0
                             ? (spec.tau / dt) * std::pow(f / tauref, spec.scatter_index)
                             : 0.0;
      double smear = 0.0;
      if (spec.dmsmear) {
        double flo = f - 0.5 * dfabs, fhi = f + 0.5 * dfabs;
        smear = kdm * spec.dm * (1.0 / (flo * flo) - 1.0 / (fhi * fhi)) / dt;
      }
      double scale = 1.0;
      if (spec.spectral_index != 0.0) scale *= std::pow(f / fref, spec.spectral_index);
      if (spec.nscint != 0)
        scale *= std::fabs(std::cos(2.0 * M_PI * spec.nscint * (f / fref) * (f / fref) + spec.phi));

      /** At a fixed channel, a rotated 2D Gaussian is a 1D Gaussian in time. **/
      slices.clear();
      double lo = INF, hi = -INF;
      for (const auto& k : coeffs) {
        double xd = x - k.xmu;
        double amp = scale * k.amp * std::exp(-(k.a - k.b * k.b / (4.0 * k.c)) * xd * xd);
        if (!(amp > 1e-9 * std::fabs(k.amp))) continue;
        double centre = k.ymu + delay - k.b * xd / (2.0 * k.c);
        double sigma = 1.0 / std::sqrt(2.0 * k.c);
        slices.push_back({amp, centre, sigma});
        lo = std::min(lo, centre - NSIGMA * sigma - 0.5 * smear - 1.0);
        hi = std::max(hi, centre + NSIGMA * sigma + 0.5 * smear + SCATTERTAIL * tau + 1.0);
      }
      if (slices.empty()) continue;
      long start = (long)std::floor(lo), stop = (long)std::ceil(hi);
      if (stop - start > MAXWINDOW)
        throw std::invalid_argument("Burst too long in one channel: " + spec.name);
      raw.assign(stop - start, 0.0);
      for (const auto& s : slices)
        for (long n = start; n < stop; ++n)
          raw[n - start] += s.amplitude * exgaussavg((double)n, s.centre, s.sigma, tau, smear);
      m_chans[ch].start = start;
      rawchans[ch] = raw;
    }

    /** Scale to Jy: from the band-averaged fluence, or the peak of the dedispersed profile. **/
    double total = 0.0;
    for (const auto& r : rawchans)
      for (double v : r) total += v;
    double modelfluence = total / nchan * dt * 1e3;
    if (!(modelfluence > 0.0)) throw std::invalid_argument("Burst has no signal: " + spec.name);
    double jy;
    if (std::isfinite(spec.fluence)) {
      jy = spec.fluence / modelfluence;
    } else {
      long first = LONG_MAX, last = LONG_MIN;
      std::vector<long> shifts(nchan, 0);
      for (int ch = 0; ch < nchan; ++ch) {
        if (rawchans[ch].empty()) continue;
        double f = freqs[ch];
        shifts[ch] = std::lround(kdm * spec.dm * (1.0 / (f * f) - 1.0 / (fmax * fmax)) / dt);
        first = std::min(first, m_chans[ch].start - shifts[ch]);
        last = std::max(last, m_chans[ch].start - shifts[ch] + (long)rawchans[ch].size());
      }
      std::vector<double> profile(last - first, 0.0);
      for (int ch = 0; ch < nchan; ++ch)
        for (size_t n = 0; n < rawchans[ch].size(); ++n)
          profile[m_chans[ch].start - shifts[ch] - first + (long)n] += rawchans[ch][n];
      double peak = *std::max_element(profile.begin(), profile.end()) / nchan;
      jy = spec.flux / peak;
    }

    /** Store in Jy, trimming samples that are negligible. **/
    double vmax = 0.0;
    for (const auto& r : rawchans)
      for (double v : r) vmax = std::max(vmax, v);
    double floor = 1e-7 * vmax;
    m_begin = LONG_MAX;
    m_end = LONG_MIN;
    for (int ch = 0; ch < nchan; ++ch) {
      const auto& r = rawchans[ch];
      size_t a = 0, b = r.size();
      while (a < b && r[a] <= floor) ++a;
      while (b > a && r[b - 1] <= floor) --b;
      ChannelProfile& prof = m_chans[ch];
      prof.start += (long)a;
      prof.values.resize(b - a);
      for (size_t n = a; n < b; ++n) prof.values[n - a] = (float)(jy * r[n]);
      if (!prof.values.empty()) {
        m_begin = std::min(m_begin, prof.start);
        m_end = std::max(m_end, prof.end());
      }
    }
    if (m_begin > m_end) m_begin = m_end = 0;
  }

  double Burst::fluence() const {
    double total = 0.0;
    for (const auto& prof : m_chans)
      for (float v : prof.values) total += v;
    return total / nchan() * m_dt * 1e3;
  }
}  // namespace arachne
