#ifndef ARACHNE_CONFIG_HPP
#define ARACHNE_CONFIG_HPP

#include <cstdint>
#include <string>
#include <vector>

#include "arachne/burst.hpp"
#include "arachne/rfi.hpp"

namespace arachne {
  /** Shared memory keys. The defaults are SPOTLIGHT's. **/
  struct ShmConfig {
    int telhdr = 1050;
    int telbuf = 1034;
    int frbhdr = 2031;
    int frbbuf = 2032;
  };

  /** How the run behaves. **/
  struct RunConfig {
    double duration = 0.0;  // Seconds of data to process; 0 means until the acquisition stops.
    int threads = 16;       // OpenMP threads, across the beams of this host.
    uint64_t seed = 0;      // Seed for all random numbers; 0 means from the clock.
    std::string log;        // Log file ("" for none). "{rank}" is replaced by the MPI rank.
    bool verbose = false;   // Log every block.
    std::string dump;       // Dump the output of the beams below to this file ("" for none).
    std::vector<int> dumpbeams;
  };

  /** Injection settings. **/
  struct InjectConfig {
    bool enabled = false;
    std::string truth = "injections.csv";  // Where rank 0 writes what was injected.
    std::string mode = "auto";  // Beam mode for the beam model: auto (from the header), IA, PA, PC.
    double gmin = 1e-3;         // Skip beams whose peak response to a burst is below this.
    int regain = 16;            // Recompute beam responses every this many blocks.
    double lookahead = 2.0;     // Generate bursts this many seconds before they arrive.
    int npol = 2;               // Polarisations summed in the data.
    double tsys = 0.0;          // System temperature (K); 0 means the band's default.
    double gain = 0.0;          // Antenna gain (K/Jy); 0 means the band's default.
  };

  /** Where a burst sits on the sky. **/
  struct Position {
    bool absolute = false;  // True: ra and dec. False: an offset from a beam.
    double ra = 0.0;        // Radians, in the frame of the header's beam positions.
    double dec = 0.0;
    int beam = -1;          // Global beam index (host * beams per host + beam).
    double dl = 0.0;        // Offsets (arcsec) from that beam, in the SIN projection.
    double dm = 0.0;
  };

  /** One burst, as given in the configuration. **/
  struct BurstConfig {
    BurstSpec spec;
    Position position;
  };

  /** arachne's whole configuration. **/
  struct Config {
    ShmConfig shm;
    RunConfig run;
    RFIConfig rfi;
    InjectConfig inject;
    std::vector<BurstConfig> bursts;
  };

  /** Read a configuration file. Bursts may be in it, or in the file named by inject.bursts. **/
  Config loadconfig(const std::string& path);

  /** Parse a configuration from a string; `base` resolves relative file names. **/
  Config parseconfig(const std::string& text, const std::string& base = ".");

  /** Read a list of bursts ([[burst]] tables) from a file. **/
  std::vector<BurstConfig> loadbursts(const std::string& path);

  /** Parse an ISO 8601 UTC time ("2026-12-13T10:00:00.25Z") into Unix seconds. **/
  double parseiso(const std::string& text);

  /** Parse sexagesimal "hh:mm:ss.s" (hours, for RA) or "dd:mm:ss.s" (degrees) into radians. **/
  double parsesexagesimal(const std::string& text, bool hours);

  /** Default system temperature (K) and antenna gain (K/Jy) of a uGMRT band, by frequency. **/
  bool banddefaults(double fmhz, double& tsys, double& gain);
}  // namespace arachne

#endif
