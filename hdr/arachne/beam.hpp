#ifndef ARACHNE_BEAM_HPP
#define ARACHNE_BEAM_HPP

#include <array>
#include <string>
#include <vector>

namespace arachne {
  /** GMRT beam modes, as in gmrtbeam. **/
  enum class BeamMode { IA, PA, PC };

  /** Parse "IA", "PA" or "PC" (case-insensitive). Returns false for anything else. **/
  bool parsemode(const std::string& name, BeamMode& mode);

  /** Greenwich mean sidereal time (radians) at a Unix time, taking UT1 = UTC. **/
  double gmst(double unixtime);

  /** Local (GMRT) mean sidereal time (radians) at a Unix time. **/
  double lst(double unixtime);

  /**
   * GMRT primary-beam power at a radius (arcmin) and frequency (MHz): the AIPS PBCOR polynomial
   * of the band (the nearest band, between bands), zero beyond its first null. From gmrtbeam.
   */
  double primarybeam(double r, double f);

  /** SIN-projected direction cosines (l, m) of (ra, dec) about (ra0, dec0). All radians. **/
  void sky2lm(double ra0, double dec0, double ra, double dec, double& l, double& m);

  /** The inverse of sky2lm. **/
  void lm2sky(double ra0, double dec0, double l, double m, double& ra, double& dec);

  /**
   * The response of the GMRT's beams, after gmrtbeam's GMRTBeam.response: for a source at a sky
   * position, seen by a beam steered to another, at a given time and frequency. The response is
   * a power pattern, normalised to 1 at the centre of an unsteered beam, and includes the
   * primary beam about the pointing centre.
   *
   * - PA: |sum_k exp(2 pi i u_k . (s - s0))|^2 / N^2, the coherent tied-array beam.
   * - PC: (PA N^2 - N) / (N^2 - N), the cross terms only; clipped at 0, since negative
   *       sidelobes cannot take power away from the noise.
   * - IA: the primary beam alone.
   *
   * Positions must all be in the same frame as the pointing (apparent coordinates of date, as
   * TGC writes them into the beam header). The hour angle uses the mean sidereal time.
   */
  class BeamModel {
  public:
    /**
     * @param mode    Beam mode.
     * @param antmask TGC antenna mask: bit i is antenna gmrt::ANTNAMES[i].
     * @param ra0     Pointing centre (radians).
     * @param dec0    Pointing centre (radians).
     */
    BeamModel(BeamMode mode, unsigned antmask, double ra0, double dec0);

    BeamMode mode() const { return m_mode; }
    int nants() const { return (int)m_xyz.size(); }

    /**
     * Response to a source at (l, m), of a beam steered to (l0, m0), all direction cosines about
     * the pointing centre, at Unix time t and frequency f (MHz).
     */
    double response(double t, double l, double m, double l0, double m0, double f) const;

    /** The response at each frequency, for sky positions of the source and the beam. **/
    void gains(double t, double ras, double decs, double rab, double decb,
               const std::vector<double>& freqs, std::vector<float>& out) const;

  private:
    BeamMode m_mode;
    double m_ra0, m_dec0;
    std::vector<std::array<double, 3>> m_xyz;

    /** Antenna (u, v, w) in metres for the pointing's hour angle at time t. **/
    void project(double t, std::vector<std::array<double, 3>>& uvw) const;
    double power(const std::vector<std::array<double, 3>>& uvw, double scale, double dl, double dm,
                 double dn) const;
  };
}  // namespace arachne

#endif
