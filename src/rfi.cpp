#include "arachne/rfi.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace arachne {
  namespace {
    /** Lower and upper quartiles of v (reordered in place), as STRIPE picks them. **/
    void quartiles(std::vector<double>& v, double& q1, double& q3) {
      size_t q = v.size() / 4;
      std::nth_element(v.begin(), v.begin() + q, v.end());
      q1 = v[q];
      std::nth_element(v.begin(), v.begin() + (v.size() - 1 - q), v.end());
      q3 = v[v.size() - 1 - q];
    }
  }  // namespace

  void runningmedian(const double* x, double* out, long n, long w) {
    if (n <= 0) return;
    w = std::max(1L, w);
    long before = w / 2;
    long after = (w - 1) / 2;
    std::vector<double> window;
    window.reserve(w);
    for (long i = 0; i < n; ++i) {
      long lo = std::max(0L, i - before);
      long hi = std::min(n - 1, i + after);
      window.assign(x + lo, x + hi + 1);
      size_t m = window.size() / 2;
      std::nth_element(window.begin(), window.begin() + m, window.end());
      double median = window[m];
      if (window.size() % 2 == 0) {
        double below = *std::max_element(window.begin(), window.begin() + m);
        median = 0.5 * (median + below);
      }
      out[i] = median;
    }
  }

  RFI::RFI(const RFIConfig& cfg, int nsamp, int nchan, double dt)
      : m_cfg(cfg), m_nsamp(nsamp), m_nchan(nchan), m_dt(dt) {
    if (nsamp < 2 || nchan < 1) throw std::invalid_argument("RFI needs at least 2 samples.");
    m_data.resize((size_t)nsamp * nchan);
    m_weights.resize(nchan);
    for (auto* w : {&m_work1, &m_work2, &m_work3, &m_work4, &m_work5}) w->resize(nchan);
    m_series.resize(nsamp);
    m_median.resize(nsamp);
    m_mask.resize(nsamp);
  }

  RFIStats RFI::run(const int8_t* in, uint8_t* out, uint64_t seed) {
    RFIStats stats;
    load(in);
    if (m_cfg.enabled) {
      Rng rng(seed);
      if (m_cfg.patch) stats.badsamps = patch(rng);
      stats.badchans = skf(rng);
      equalize();
      baseline();
    }
    store(out);
    return stats;
  }

  void RFI::load(const int8_t* in) {
    /** The TEL data are signed: no offset (Ares added 64 to data read as unsigned). **/
    for (size_t k = 0; k < m_data.size(); ++k) m_data[k] = (float)in[k];
  }

  long RFI::patch(Rng& rng) {
    const long ns = m_nsamp, nc = m_nchan;

    /** Flag samples whose spectrum has zero variance, and their neighbours. **/
    std::fill(m_mask.begin(), m_mask.end(), 0);
    for (long i = 0; i < ns; ++i) {
      const float* row = &m_data[i * nc];
      double sum = 0.0, sq = 0.0;
      for (long j = 0; j < nc; ++j) {
        sum += row[j];
        sq += (double)row[j] * row[j];
      }
      double mean = sum / nc;
      if (sq / nc - mean * mean <= 0.0) {
        m_mask[i] = 1;
        if (i > 0) m_mask[i - 1] = 1;
        if (i < ns - 1) m_mask[i + 1] = 1;
      }
    }
    long nbad = std::count(m_mask.begin(), m_mask.end(), (uint8_t)1);
    if (nbad == 0) return 0;

    /** Channel statistics from the samples that were NOT flagged (STRIPE skipped them all). **/
    std::vector<double>& mean = m_work1;
    std::vector<double>& var = m_work2;
    std::fill(mean.begin(), mean.end(), 0.0);
    std::fill(var.begin(), var.end(), 0.0);
    long ngood = ns - nbad;
    for (long i = 0; i < ns; ++i) {
      if (m_mask[i]) continue;
      const float* row = &m_data[i * nc];
      for (long j = 0; j < nc; ++j) {
        mean[j] += row[j];
        var[j] += (double)row[j] * row[j];
      }
    }
    for (long j = 0; j < nc; ++j) {
      if (ngood > 0) {
        mean[j] /= ngood;
        var[j] = std::max(0.0, var[j] / ngood - mean[j] * mean[j]);
      }
    }

    /** Fill the flagged samples. **/
    for (long i = 0; i < ns; ++i) {
      if (!m_mask[i]) continue;
      float* row = &m_data[i * nc];
      for (long j = 0; j < nc; ++j)
        row[j] = (m_cfg.fill == Fill::MEAN) ? (float)mean[j]
                                            : (float)rng.normal(mean[j], std::sqrt(var[j]));
    }
    return nbad;
  }

  long RFI::skf(Rng& rng) {
    const long ns = m_nsamp, nc = m_nchan;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<double>& chmean = m_work1;
    std::vector<double>& chstd = m_work2;
    std::vector<double>& chskew = m_work3;
    std::vector<double>& chkurt = m_work4;
    std::vector<double>& chcorr = m_work5;

    /** Moments and lag-1 autocorrelation of each channel. **/
    for (long j = 0; j < nc; ++j) {
      double m1 = 0, m2 = 0, m3 = 0, m4 = 0, corr = 0;
      double last = m_data[j];
      for (long i = 0; i < ns; ++i) {
        double v = m_data[i * nc + j];
        double v2 = v * v;
        m1 += v;
        m2 += v2;
        m3 += v2 * v;
        m4 += v2 * v2;
        if (i > 0) corr += v * last;  // STRIPE also added v0 * v0 here.
        last = v;
      }
      m1 /= ns;
      m2 /= ns;
      m3 /= ns;
      m4 /= ns;
      corr /= (ns - 1);
      double mu2 = m1 * m1;
      double var = m2 - mu2;
      chmean[j] = m1;
      m_weights[j] = 1;
      if (var > 0.0) {
        chstd[j] = std::sqrt(var);
        chskew[j] = (m3 - 3.0 * m2 * m1 + 2.0 * mu2 * m1) / (var * chstd[j]);
        chkurt[j] = (m4 - 4.0 * m3 * m1 + 6.0 * m2 * mu2 - 3.0 * mu2 * mu2) / (var * var) - 3.0;
        chcorr[j] = (corr - mu2) / var;
      } else {
        /** A constant channel carries no information: zap it, and keep it out of the IQR. **/
        chstd[j] = 1.0;
        chskew[j] = chkurt[j] = chcorr[j] = nan;
        m_weights[j] = 0;
      }
    }

    /** Zap channels whose skewness, kurtosis or autocorrelation lie far outside the IQR. **/
    if (m_cfg.thresig >= 0) {
      std::vector<double> vals;
      vals.reserve(nc);
      for (std::vector<double>* stat : {&chkurt, &chskew, &chcorr}) {
        vals.clear();
        for (long j = 0; j < nc; ++j)
          if (m_weights[j]) vals.push_back((*stat)[j]);
        if (vals.size() < 4) break;
        double q1, q3;
        quartiles(vals, q1, q3);
        double lo = q1 - m_cfg.thresig * (q3 - q1);
        double hi = q3 + m_cfg.thresig * (q3 - q1);
        for (long j = 0; j < nc; ++j)
          if (!((*stat)[j] >= lo && (*stat)[j] <= hi)) m_weights[j] = 0;
      }
    }

    /** Normalise the good channels; replace the bad ones with unit Gaussian noise. **/
    long nbad = 0;
    for (long j = 0; j < nc; ++j) nbad += !m_weights[j];
    for (long i = 0; i < ns; ++i) {
      float* row = &m_data[i * nc];
      for (long j = 0; j < nc; ++j)
        row[j] = m_weights[j] ? (float)((row[j] - chmean[j]) / chstd[j]) : (float)rng.normal();
    }
    return nbad;
  }

  void RFI::equalize() {
    const long ns = m_nsamp, nc = m_nchan;
    std::vector<double>& sum = m_work1;
    std::vector<double>& sq = m_work2;
    std::fill(sum.begin(), sum.end(), 0.0);
    std::fill(sq.begin(), sq.end(), 0.0);
    for (long i = 0; i < ns; ++i) {
      const float* row = &m_data[i * nc];
      for (long j = 0; j < nc; ++j) {
        sum[j] += row[j];
        sq[j] += (double)row[j] * row[j];
      }
    }
    for (long j = 0; j < nc; ++j) {
      double mean = sum[j] / ns;
      double var = sq[j] / ns - mean * mean;
      double std = var > 0.0 ? std::sqrt(var) : 0.0;
      sum[j] = mean;
      sq[j] = std > 0.0 ? std : 1.0;
    }
    for (long i = 0; i < ns; ++i) {
      float* row = &m_data[i * nc];
      for (long j = 0; j < nc; ++j) row[j] = (float)((row[j] - sum[j]) / sq[j]);
    }
  }

  void RFI::baseline() {
    if (m_cfg.width <= 0.0) return;
    const long ns = m_nsamp, nc = m_nchan;

    /** The band-averaged time series, and its running median. **/
    for (long i = 0; i < ns; ++i) {
      const float* row = &m_data[i * nc];
      double sum = 0.0;
      for (long j = 0; j < nc; ++j) sum += row[j];
      m_series[i] = sum / nc;
    }
    long w = std::max(1L, (long)(m_cfg.width / m_dt));
    runningmedian(m_series.data(), m_median.data(), ns, w);

    /** Fit x_ij = alpha_j * s_i + beta_j in each channel, by least squares, and subtract it. **/
    std::vector<double>& xe = m_work1;
    std::vector<double>& xs = m_work2;
    std::fill(xe.begin(), xe.end(), 0.0);
    std::fill(xs.begin(), xs.end(), 0.0);
    double se = 0.0, ss = 0.0;
    for (long i = 0; i < ns; ++i) {
      const float* row = &m_data[i * nc];
      double s = m_median[i];
      for (long j = 0; j < nc; ++j) {
        xe[j] += row[j];
        xs[j] += row[j] * s;
      }
      se += s;
      ss += s * s;
    }
    std::vector<double>& alpha = m_work3;
    std::vector<double>& beta = m_work4;
    double denom = se * se - ss * (double)ns;
    bool flat = std::fabs(denom) <= 1e-12 * std::max(1.0, ss * (double)ns);
    for (long j = 0; j < nc; ++j) {
      if (flat) {
        /** A flat baseline: the fit is degenerate, so just remove the channel mean. **/
        alpha[j] = 0.0;
        beta[j] = xe[j] / ns;
      } else {
        alpha[j] = (xe[j] * se - xs[j] * (double)ns) / denom;
        beta[j] = (xs[j] * se - xe[j] * ss) / denom;
      }
    }
    for (long i = 0; i < ns; ++i) {
      float* row = &m_data[i * nc];
      double s = m_median[i];
      for (long j = 0; j < nc; ++j) row[j] -= (float)(alpha[j] * s + beta[j]);
    }
  }

  void RFI::store(uint8_t* out) const {
    double sum = 0.0, sq = 0.0;
    for (float v : m_data) {
      sum += v;
      sq += (double)v * v;
    }
    double n = (double)m_data.size();
    double mean = sum / n;
    double var = sq / n - mean * mean;
    double std = var > 0.0 ? std::sqrt(var) : 0.0;
    if (!(std > 0.0) || !std::isfinite(std)) {
      uint8_t level = (uint8_t)std::clamp(std::lround(m_cfg.outmean), 0L, 255L);
      std::fill(out, out + m_data.size(), level);
      return;
    }
    double scale = m_cfg.outstd / std;
    double offset = m_cfg.outmean - scale * mean;
    for (size_t k = 0; k < m_data.size(); ++k) {
      double v = std::round(scale * m_data[k] + offset);
      out[k] = (uint8_t)std::clamp(v, 0.0, 255.0);
    }
  }
}  // namespace arachne
