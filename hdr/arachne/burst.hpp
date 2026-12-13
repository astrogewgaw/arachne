#ifndef ARACHNE_BURST_HPP
#define ARACHNE_BURST_HPP

#include <limits>
#include <string>
#include <vector>

namespace arachne {
  /** Dispersion constant (s MHz^2 cm^3 / pc), the one shazam and most search codes use. **/
  constexpr double KDM = 1.0 / 2.41e-4;
  constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

  /** One 2D Gaussian component of a burst, in the (frequency, time) plane. **/
  struct Component {
    double amplitude = 1.0;      // Relative intensity.
    double sigma_time = 1e-3;    // Width in time (s).
    double sigma_freq = 1e9;     // Width in frequency (MHz). The default is flat across the band.
    double center_freq = NaN;    // Centre in frequency (MHz). NaN: the centre of the band.
    double theta = 0.0;          // Rotation in the (channel, sample) plane (radians), as in will.
    double offset = 0.0;         // Time offset from the burst's arrival time (s).
  };

  /** Everything that describes one simulated burst. **/
  struct BurstSpec {
    std::string name;
    double t0 = NaN;       // Arrival time at the top of the band (Unix seconds).
    double toffset = NaN;  // Or: arrival time in seconds after the run's reference time.
    double ra = 0.0;       // Sky position (radians, J2000/apparent, same frame as the beams).
    double dec = 0.0;
    double dm = 0.0;           // Dispersion measure (pc / cm^3).
    double fluence = NaN;      // Band-averaged fluence (Jy ms), or ...
    double flux = NaN;         // ... band-averaged peak flux density (Jy), after dedispersion.
    std::vector<Component> components;
    double tau = 0.0;            // Scattering time at tau_ref_freq (s).
    double tau_ref_freq = NaN;   // MHz. NaN: the middle channel, as in will.
    double scatter_index = -4.0;
    double spectral_index = 0.0;
    int nscint = 0;              // Number of scintles across the band, as in will.
    double phi = 0.0;            // Phase of the scintillation.
    bool dmsmear = false;        // Smear each channel by its intra-channel dispersion delay.
  };

  /** The signal in one channel: values in Jy, starting at an absolute sample number. **/
  struct ChannelProfile {
    long start = 0;
    std::vector<float> values;
    long end() const { return start + (long)values.size(); }
  };

  /**
   * A burst as seen by one beam's channels: the noise-free (expected) dynamic spectrum of
   * will's GaussPulse, stored channel by channel over just the samples where it is non-zero,
   * because a dispersed burst can span many seconds.
   *
   * Samples are counted on an absolute grid (sample n covers n - 1/2 to n + 1/2). The burst
   * arrives at the top of the band at sample position p0, which need not be a whole number.
   */
  class Burst {
  public:
    /**
     * @param spec  The burst.
     * @param freqs Centre frequency of each channel (MHz), in the data's own channel order.
     * @param dt    Sampling time (s).
     * @param p0    Arrival at the top of the band, in (fractional) samples on the absolute grid.
     * @param kdm   Dispersion constant, for comparing with codes that use another one.
     */
    Burst(const BurstSpec& spec, const std::vector<double>& freqs, double dt, double p0,
          double kdm = KDM);

    const BurstSpec& spec() const { return m_spec; }
    int nchan() const { return (int)m_chans.size(); }
    const ChannelProfile& channel(int c) const { return m_chans[c]; }
    long begin() const { return m_begin; }  // First sample with signal, in any channel.
    long end() const { return m_end; }      // One past the last.
    double fluence() const;                 // Band-averaged fluence (Jy ms).

  private:
    BurstSpec m_spec;
    double m_dt;
    std::vector<ChannelProfile> m_chans;
    long m_begin = 0;
    long m_end = 0;
  };

  /**
   * A Gaussian of unit amplitude, convolved with a unit-area boxcar `smear` samples wide and a
   * one-sided exponential of scale `tau` samples, averaged over the sample n - 1/2 to n + 1/2.
   * Port of will's exgauss_sample_average (and gaussian_sample_average when tau = smear = 0).
   */
  double exgaussavg(double n, double mu, double sig, double tau, double smear);
}  // namespace arachne

#endif
