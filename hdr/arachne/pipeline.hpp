#ifndef ARACHNE_PIPELINE_HPP
#define ARACHNE_PIPELINE_HPP

#include <shazam/frb.h>
#include <shazam/tel.h>

#include <csignal>
#include <cstdint>
#include <fstream>
#include <memory>
#include <vector>

#include "arachne/beam.hpp"
#include "arachne/burst.hpp"
#include "arachne/config.hpp"
#include "arachne/rfi.hpp"

namespace arachne {
  /**
   * Reads the TEL ring buffer, injects bursts, mitigates RFI, flips the band if needed, and
   * writes the FRB ring buffer: Ares's job, on one beam host (one MPI rank), plus injection.
   *
   * The record bookkeeping follows Ares's process_acq: records are processed in sequence; if
   * processing falls more than a ring's worth behind, it jumps ahead; missing and bad records
   * are skipped, as Ares does. Every 32 TEL records make one FRB block.
   */
  class Pipeline {
  public:
    Pipeline(const Config& cfg, int rank, int nranks);
    ~Pipeline();

    /** Run until the duration is reached, the acquisition stops, or `stop` is set. **/
    int run(volatile std::sig_atomic_t& stop);

    /** What one call of step() did. **/
    enum class Status { DONE, WAIT, SKIP, STOP };

    /** Look at the TEL ring buffer once, and process the next record if it is there. **/
    Status step();

    long processed() const { return m_processed; }

  private:
    /** A burst to inject, and its state. **/
    struct Pending {
      BurstConfig cfg;
      double t0 = 0.0;   // Arrival at the top of the band (Unix seconds).
      double ra = 0.0;   // Resolved sky position (radians).
      double dec = 0.0;
      std::unique_ptr<Burst> burst;           // Generated when it is about to arrive.
      std::vector<std::vector<float>> gains;  // Per local beam, per channel; empty if negligible.
      long gainblk = 0;                       // Block at which the gains were last computed.
      bool done = false;
    };

    Config m_cfg;
    int m_rank;
    int m_nranks;
    uint64_t m_seed;

    shazam::TELRing m_tel;
    std::unique_ptr<shazam::BeamHeaderType> m_hdr;  // The FRB header, built from the TEL header.
    std::unique_ptr<shazam::FRBRing> m_frb;

    int m_nf = 0;
    int m_nbeams = 0;
    int m_beam0 = 0;  // Global index of this host's first beam.
    double m_dt = 0.0;
    bool m_flipped = false;
    std::vector<double> m_freqs;  // Channel frequencies (MHz), in the TEL data's order.

    /** Ares's bookkeeping. **/
    unsigned m_dataseq = 0;  // Next TEL block expected.
    int m_recnum = 0;        // Record expected to hold it.
    unsigned m_frbseq = 0;   // FRB block being written.
    int m_frbslot = 0;       // Its slot.
    int m_sub = 0;           // TEL record within it.
    long m_processed = 0;

    /** Per-thread work space. **/
    std::vector<std::unique_ptr<RFI>> m_rfi;
    std::vector<std::vector<int8_t>> m_in;
    std::vector<std::vector<uint8_t>> m_out;
    std::vector<std::vector<float>> m_mu, m_sigma;

    /** Injection. **/
    std::unique_ptr<BeamModel> m_model;
    std::vector<double> m_beamra, m_beamdec;  // Every beam's position (global index).
    double m_sigjy = 0.0;                     // Radiometer noise per sample and channel (Jy).
    std::vector<Pending> m_bursts;
    std::ofstream m_truth;

    /** Debug dumps, one file per beam. **/
    std::vector<std::pair<int, std::unique_ptr<std::ofstream>>> m_dumps;

    void setupinjection();
    void schedule(double now, unsigned seq);
    void computegains(Pending& p, double now, long blk);
    void writetruth(const Pending& p);
    void process(int rec, unsigned seq);
    void updatefrb(int rec);
  };
}  // namespace arachne

#endif
