#ifndef ARACHNE_RFI_HPP
#define ARACHNE_RFI_HPP

#include <cstdint>
#include <vector>

#include "arachne/rng.hpp"

namespace arachne {
  /** How flagged samples are filled. **/
  enum class Fill { MEAN, RAND };

  /** RFI mitigation settings. The defaults are those SPOTLIGHT uses with STRIPE. **/
  struct RFIConfig {
    bool enabled = true;     // If false, only rescale the data to 8 bits.
    bool patch = false;      // Run the patch filter (off in Ares).
    Fill fill = Fill::RAND;  // How the patch filter fills flagged samples.
    double thresig = 4.0;    // SKF threshold, in units of the inter-quartile range.
    double width = 0.5;      // Running-median window of the baseline filter (s). <= 0 disables it.
    double outmean = 64.0;   // Mean of the 8-bit output.
    double outstd = 3.0;     // Standard deviation of the 8-bit output.
  };

  /** What one block's mitigation did. **/
  struct RFIStats {
    long badchans = 0;  // Channels zapped by the SKF.
    long badsamps = 0;  // Time samples zapped by the patch filter.
  };

  /**
   * Time-domain RFI mitigation of one block of one beam: a port of STRIPE (itself adapted from
   * PulsarX's filtool), on signed 8-bit input, with STRIPE's quirks fixed (see the README).
   *
   * The chain is: int8 -> float, [patch filter], skewness-kurtosis filter, equalisation,
   * baseline filter, then a rescale to uint8 with the configured mean and standard deviation.
   * Data are (nsamp x nchan), time along the slow axis. One RFI object per thread: it owns its
   * work buffers so that a block needs no allocation.
   */
  class RFI {
  public:
    RFI(const RFIConfig& cfg, int nsamp, int nchan, double dt);

    /** Run the whole chain. The seed fixes the noise used to fill flagged data. **/
    RFIStats run(const int8_t* in, uint8_t* out, uint64_t seed);

    /** The stages, exposed for testing. They work on the internal float buffer. **/
    void load(const int8_t* in);
    long patch(Rng& rng);
    long skf(Rng& rng);
    void equalize();
    void baseline();
    void store(uint8_t* out) const;

    std::vector<float>& data() { return m_data; }
    const std::vector<uint8_t>& weights() const { return m_weights; }
    int nsamp() const { return m_nsamp; }
    int nchan() const { return m_nchan; }

  private:
    RFIConfig m_cfg;
    int m_nsamp;
    int m_nchan;
    double m_dt;
    std::vector<float> m_data;
    std::vector<uint8_t> m_weights;
    std::vector<double> m_work1, m_work2, m_work3, m_work4, m_work5;
    std::vector<double> m_series, m_median;
    std::vector<uint8_t> m_mask;
  };

  /**
   * Running median of x over a window of w samples centred on each sample (w/2 before and
   * (w-1)/2 after), truncated at the ends. Exact, including for repeated values.
   */
  void runningmedian(const double* x, double* out, long n, long w);
}  // namespace arachne

#endif
