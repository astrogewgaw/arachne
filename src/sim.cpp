/**
 * arachne-sim: write a fake TEL ring buffer, so that arachne can be run and tested off site.
 *
 * Each record holds every beam's 800 x nf samples of signed 8-bit Gaussian noise, over a
 * bandpass, with optional RFI (a few bad channels and broadband bursts of interference).
 * Records are written in real time (or faster, with --speed), with the flags and GPS
 * timestamps the beamformer would set. The keys default to 3050/3034, not SPOTLIGHT's.
 */

#include <shazam/tel.h>
#include <spdlog/spdlog.h>

#include <CLI11.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstring>
#include <memory>
#include <thread>
#include <vector>

#include "arachne/beam.hpp"
#include "arachne/rng.hpp"

namespace {
  volatile std::sig_atomic_t stopping = 0;
  void onsignal(int) { stopping = 1; }
}  // namespace

int main(int argc, char* argv[]) {
  CLI::App app{"arachne-sim: write a fake SPOTLIGHT TEL ring buffer."};
  argv = app.ensure_utf8(argv);

  int hdrkey = 3050, bufkey = 3034, nf = 4096, nbeams = 4, hostid = 0, nhosts = 1;
  double fh = 500.0, bw = 200.0, dt = 1.31072e-3, sigma = 8.0, speed = 1.0, spacing = 4.0;
  double ra = 83.63, dec = 22.01, start = -1.0;
  long blocks = 0;
  unsigned antmask = (1u << 30) - 1;
  uint64_t seed = 1;
  std::string beammode = "PC";
  bool flipped = false, rfi = false, keep = false;
  app.add_option("--hdrkey", hdrkey, "Header key.");
  app.add_option("--bufkey", bufkey, "Buffer key.");
  app.add_option("--nf", nf, "Channels.");
  app.add_option("--nbeams", nbeams, "Beams on this host.");
  app.add_option("--hostid", hostid, "Host (beam host) number.");
  app.add_option("--nhosts", nhosts, "Number of beam hosts (for the beam positions).");
  app.add_option("--fh", fh, "Highest frequency (MHz).");
  app.add_option("--bw", bw, "Bandwidth (MHz).");
  app.add_option("--dt", dt, "Sampling time (s).");
  app.add_option("--ra", ra, "Pointing RA (degrees).");
  app.add_option("--dec", dec, "Pointing DEC (degrees).");
  app.add_option("--spacing", spacing, "Beam spacing (arcsec), on a square grid.");
  app.add_option("--antmask", antmask, "Antenna mask.");
  app.add_option("--beammode", beammode, "Beam mode written in the header.");
  app.add_option("--sigma", sigma, "Noise level (counts).");
  app.add_option("--blocks", blocks, "Records to write (0: until interrupted).");
  app.add_option("--speed", speed, "Speed-up over real time (0: as fast as possible).");
  app.add_option("--start", start, "Unix time of the first sample (default: now).");
  app.add_option("--seed", seed, "Random seed.");
  app.add_flag("--flipped", flipped, "Write net_sign = -1 (channel 0 lowest), so arachne flips.");
  app.add_flag("--rfi", rfi, "Add RFI.");
  app.add_flag("--keep", keep, "Leave the shared memory in place on exit.");
  CLI11_PARSE(app, argc, argv);

  /** The header. **/
  shazam::HeaderInfo info;
  info.nf = nf;
  info.bw = bw;
  info.df = bw / nf;
  info.fh = fh;
  info.fl = fh - bw + 0.5 * info.df;
  info.dt = dt;
  info.flipped = flipped;
  info.ra = ra * M_PI / 180.0;
  info.dec = dec * M_PI / 180.0;
  info.source = "SIMULATED";
  info.observer = "arachne-sim";
  info.gtaccode = "99_999";
  info.gtactitle = "Simulated data";
  info.beammode = beammode;
  info.antmaskpol1 = info.antmaskpol2 = antmask;
  info.hostid = info.beamid = hostid;
  info.hostname = "sim" + std::to_string(hostid);
  info.nbeams = nbeams * nhosts;
  info.nbeamspernode = nbeams;
  auto hdr = std::make_unique<shazam::BeamHeaderType>();
  std::memset(hdr.get(), 0, sizeof(shazam::BeamHeaderType));
  shazam::writehdr(hdr.get(), info);

  /** Beams on a square grid about the pointing, numbered across all hosts. **/
  int total = nbeams * nhosts, side = (int)std::ceil(std::sqrt((double)total));
  auto& steer = hdr->BeamGenHdr.BeamSteeringParams;
  for (int g = 0; g < total; ++g) {
    double l = (g % side - 0.5 * (side - 1)) * spacing * M_PI / 180.0 / 3600.0;
    double m = (g / side - 0.5 * (side - 1)) * spacing * M_PI / 180.0 / 3600.0;
    double bra, bdec;
    arachne::lm2sky(info.ra, info.dec, l, m, bra, bdec);
    steer.RA[g] = (float)bra;
    steer.DEC[g] = (float)bdec;
  }

  shazam::TELRing::destroy(hdrkey, bufkey);
  shazam::TELRing tel(*hdr, hdrkey, bufkey);
  spdlog::info("Simulating {} beams x {} channels at keys {}/{} ({:.1f} MB per record).", nbeams,
               nf, hdrkey, bufkey, tel.recsize() / 1e6);

  /** A pool of quantised unit noise, read at random offsets, keeps this fast. **/
  arachne::Rng rng(seed);
  const long blksize = tel.blksize();
  std::vector<int8_t> pool(16 * blksize);
  for (auto& v : pool) v = (int8_t)std::clamp(std::lround(rng.normal(0.0, sigma)), -100L, 100L);
  std::vector<int> bandpass(nf);
  for (int c = 0; c < nf; ++c) bandpass[c] = (int)std::lround(10.0 * std::sin(3.0 * M_PI * c / nf));
  std::vector<int8_t> blk(blksize);

  std::signal(SIGINT, onsignal);
  std::signal(SIGTERM, onsignal);
  double t0 = start >= 0 ? start
                         : std::chrono::duration<double>(
                               std::chrono::system_clock::now().time_since_epoch())
                               .count();
  auto wall0 = std::chrono::steady_clock::now();
  const double blktime = tel.blktime();
  shazam::GlobalInfoType* buf = tel.bufptr();
  buf->acq_flag = shazam::GPSpresent;
  buf->ref_time = 0;

  for (unsigned seq = 0; !stopping && (blocks <= 0 || seq < (unsigned)blocks); ++seq) {
    int r = (int)(seq % shazam::TELRing::maxrecs());
    shazam::RecType& rec = tel.rec(r);
    rec.rec_flag = shazam::Marked;
    for (int b = 0; b < nbeams; ++b) {
      long off = (long)(rng.uniform() * (pool.size() - blksize)) / nf * nf;
      for (long k = 0; k < blksize; ++k) {
        int c = (int)(k % nf);
        int v = pool[off + k] + bandpass[c];
        if (rfi && (c == nf / 3 || c == nf / 3 + 1)) v += (int)(40 * std::sin(0.3 * (k / nf)));
        if (rfi && (k / nf) % 200 == 17) v += 30;  // A broadband burst every 200 samples.
        blk[k] = (int8_t)std::clamp(v, -128, 127);
      }
      tel.putrec(r, b, blk.data());
    }
    double t = t0 + seq * blktime;
    rec.rec_seq = seq;
    rec.timestamp_gps.tv_sec = (time_t)std::floor(t);
    rec.timestamp_gps.tv_usec = (suseconds_t)std::floor((t - std::floor(t)) * 1e6);
    rec.blk_nano = std::fmod(t * 1e9, 1e3);
    rec.pc_time = std::fmod(t, 86400.0);
    rec.rec_time = rec.pc_time;
    rec.rec_flag = shazam::GoodData;
    buf->rec_ind = (int)seq + 1;
    buf->blk_seq[buf->blk_ind] = seq;
    buf->blk_ind = (buf->blk_ind + 1) % shazam::MaxBLK;

    if (seq % 32 == 0) spdlog::info("Wrote block {}.", seq);
    if (speed > 0) {
      auto due = wall0 + std::chrono::duration<double>((seq + 1) * blktime / speed);
      std::this_thread::sleep_until(due);
    }
  }

  /** Tell readers the acquisition is over, give them a moment, and clean up. **/
  buf->acq_flag |= shazam::AcqOver;
  spdlog::info("Acquisition over.");
  if (!keep) {
    std::this_thread::sleep_for(std::chrono::seconds(3));
    shazam::TELRing::destroy(hdrkey, bufkey);
  }
  return 0;
}
