#include "arachne/beam.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <stdexcept>

#include "arachne/gmrt.hpp"

namespace arachne {
  namespace {
    constexpr double ARCMIN = 180.0 * 60.0 / M_PI;  // Arcminutes in a radian.

    double polyval(const double* c, double x) {
      return c[0] + x * (c[1] + x * (c[2] + x * (c[3] + x * c[4])));
    }

    /** Where a band's polynomial stops being valid: its first root, else its first minimum. **/
    double validlimit(const gmrt::Band& band) {
      const double step = 0.01, xmax = 2e4;
      double prev = polyval(band.poly, 0.0);
      double prevslope = -1.0;
      for (double x = step; x < xmax; x += step) {
        double y = polyval(band.poly, x);
        if (y <= 0.0) {
          /** Refine the root by bisection. **/
          double lo = x - step, hi = x;
          for (int i = 0; i < 60; ++i) {
            double mid = 0.5 * (lo + hi);
            (polyval(band.poly, mid) > 0.0 ? lo : hi) = mid;
          }
          return 0.5 * (lo + hi);
        }
        double slope = y - prev;
        if (prevslope < 0.0 && slope > 0.0) return x - step;
        prev = y;
        prevslope = slope;
      }
      return xmax;
    }

    const gmrt::Band& bandat(double f) {
      for (const auto& b : gmrt::BANDS)
        if (f >= b.flo && f < b.fhi) return b;
      double lo = gmrt::BANDS[0].flo, hi = gmrt::BANDS[3].fhi;
      if (f < lo || f > hi) throw std::out_of_range("Frequency outside the uGMRT bands.");
      const gmrt::Band* best = &gmrt::BANDS[0];
      double gap = INFINITY;
      for (const auto& b : gmrt::BANDS) {
        double d = std::min(std::fabs(f - b.flo), std::fabs(f - b.fhi));
        if (d < gap) {
          gap = d;
          best = &b;
        }
      }
      return *best;
    }
  }  // namespace

  bool parsemode(const std::string& name, BeamMode& mode) {
    std::string up(name);
    std::transform(up.begin(), up.end(), up.begin(), [](unsigned char c) { return std::toupper(c); });
    if (up == "IA") mode = BeamMode::IA;
    else if (up == "PA") mode = BeamMode::PA;
    else if (up == "PC") mode = BeamMode::PC;
    else return false;
    return true;
  }

  double gmst(double unixtime) {
    /** IAU 1982 GMST, as a function of the Julian date (UT1 = UTC is close enough here). **/
    double jd = unixtime / 86400.0 + 2440587.5;
    double d = jd - 2451545.0;
    double t = d / 36525.0;
    double deg = 280.46061837 + 360.98564736629 * d + 0.000387933 * t * t - t * t * t / 38710000.0;
    deg = std::fmod(deg, 360.0);
    if (deg < 0) deg += 360.0;
    return deg * M_PI / 180.0;
  }

  double lst(double unixtime) { return std::fmod(gmst(unixtime) + gmrt::LONGITUDE, 2.0 * M_PI); }

  double primarybeam(double r, double f) {
    const gmrt::Band& band = bandat(f);
    static const double limits[4] = {validlimit(gmrt::BANDS[0]), validlimit(gmrt::BANDS[1]),
                                     validlimit(gmrt::BANDS[2]), validlimit(gmrt::BANDS[3])};
    double x = (r * f / 1e3) * (r * f / 1e3);
    double limit = limits[&band - gmrt::BANDS];
    if (x >= limit) return 0.0;
    return std::clamp(polyval(band.poly, x), 0.0, 1.0);
  }

  void sky2lm(double ra0, double dec0, double ra, double dec, double& l, double& m) {
    l = std::cos(dec) * std::sin(ra - ra0);
    m = std::sin(dec) * std::cos(dec0) - std::cos(dec) * std::sin(dec0) * std::cos(ra - ra0);
  }

  void lm2sky(double ra0, double dec0, double l, double m, double& ra, double& dec) {
    double n = std::sqrt(1.0 - l * l - m * m);
    dec = std::asin(m * std::cos(dec0) + n * std::sin(dec0));
    ra = ra0 + std::atan2(l, n * std::cos(dec0) - m * std::sin(dec0));
  }

  BeamModel::BeamModel(BeamMode mode, unsigned antmask, double ra0, double dec0)
      : m_mode(mode), m_ra0(ra0), m_dec0(dec0) {
    for (int i = 0; i < gmrt::NANTS; ++i)
      if (antmask & (1u << i)) m_xyz.push_back({gmrt::ANTXYZ[i][0], gmrt::ANTXYZ[i][1], gmrt::ANTXYZ[i][2]});
    if (m_mode != BeamMode::IA && m_xyz.size() < 2)
      throw std::invalid_argument("A phased beam needs at least two antennas.");
  }

  void BeamModel::project(double t, std::vector<std::array<double, 3>>& uvw) const {
    /** Thompson, Moran & Swenson eq. 4.1, as gmrtbeam's xyz2uvw (but in metres). **/
    double ha = lst(t) - m_ra0;
    double sh = std::sin(ha), ch = std::cos(ha), sd = std::sin(m_dec0), cd = std::cos(m_dec0);
    uvw.resize(m_xyz.size());
    for (size_t k = 0; k < m_xyz.size(); ++k) {
      const auto& p = m_xyz[k];
      uvw[k] = {sh * p[0] + ch * p[1], -sd * ch * p[0] + sd * sh * p[1] + cd * p[2],
                cd * ch * p[0] - cd * sh * p[1] + sd * p[2]};
    }
  }

  double BeamModel::power(const std::vector<std::array<double, 3>>& uvw, double scale, double dl,
                          double dm, double dn) const {
    if (m_mode == BeamMode::IA) return 1.0;
    std::complex<double> v(0.0, 0.0);
    for (const auto& p : uvw) {
      double phase = 2.0 * M_PI * scale * (p[0] * dl + p[1] * dm + p[2] * dn);
      v += std::complex<double>(std::cos(phase), std::sin(phase));
    }
    double n = (double)uvw.size();
    double pa = std::norm(v);
    if (m_mode == BeamMode::PA) return pa / (n * n);
    return std::max(0.0, (pa - n) / (n * n - n));
  }

  double BeamModel::response(double t, double l, double m, double l0, double m0, double f) const {
    std::vector<std::array<double, 3>> uvw;
    project(t, uvw);
    double n = std::sqrt(1.0 - l * l - m * m), n0 = std::sqrt(1.0 - l0 * l0 - m0 * m0);
    double scale = f * 1e6 / gmrt::CLIGHT;
    return power(uvw, scale, l - l0, m - m0, n - n0) * primarybeam(std::hypot(l, m) * ARCMIN, f);
  }

  void BeamModel::gains(double t, double ras, double decs, double rab, double decb,
                        const std::vector<double>& freqs, std::vector<float>& out) const {
    double l, m, l0, m0;
    sky2lm(m_ra0, m_dec0, ras, decs, l, m);
    sky2lm(m_ra0, m_dec0, rab, decb, l0, m0);
    double n = std::sqrt(1.0 - l * l - m * m), n0 = std::sqrt(1.0 - l0 * l0 - m0 * m0);
    double r = std::hypot(l, m) * ARCMIN;
    std::vector<std::array<double, 3>> uvw;
    project(t, uvw);
    out.resize(freqs.size());
    for (size_t c = 0; c < freqs.size(); ++c) {
      double scale = freqs[c] * 1e6 / gmrt::CLIGHT;
      out[c] = (float)(power(uvw, scale, l - l0, m - m0, n - n0) * primarybeam(r, freqs[c]));
    }
  }
}  // namespace arachne
