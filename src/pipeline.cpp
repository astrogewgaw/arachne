#include "arachne/pipeline.hpp"

#include <omp.h>
#include <spdlog/fmt/fmt.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <atomic>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <thread>

#include "arachne/comm.hpp"
#include "arachne/inject.hpp"
#include "arachne/rng.hpp"

namespace arachne {
  namespace {
    constexpr double ARCSEC = M_PI / 180.0 / 3600.0;
    constexpr int FRBSUBS = shazam::FRBRing::subblks();
    constexpr int NSAMP = shazam::TELRing::blksamps();
    constexpr int MAXRECS = shazam::TELRing::maxrecs();

    int wrap(long r) { return (int)(((r % MAXRECS) + MAXRECS) % MAXRECS); }
  }  // namespace

  Pipeline::Pipeline(const Config& cfg, int rank, int nranks)
      : m_cfg(cfg),
        m_rank(rank),
        m_nranks(nranks),
        m_seed(cfg.run.seed),
        m_tel(cfg.shm.telhdr, cfg.shm.telbuf) {
    if (m_seed == 0)
      m_seed = (uint64_t)std::chrono::system_clock::now().time_since_epoch().count();
    /** Every rank must use the same seed, so the run can be reproduced from rank 0's log. **/
    m_seed = (uint64_t)comm::broadcast((double)(m_seed >> 11)) << 11;

    const shazam::HeaderInfo& info = m_tel.info();
    m_nf = info.nf;
    m_nbeams = info.nbeamspernode;
    m_beam0 = info.beamid * info.nbeamspernode;
    m_dt = info.dt;
    m_flipped = info.flipped;
    if (!(m_dt > 0.0)) throw std::runtime_error("The TEL header has no sampling time.");

    /** Channel frequencies in the TEL data's own order. Flipped data start at the bottom. **/
    double df = std::fabs(info.df);
    m_freqs.resize(m_nf);
    for (int c = 0; c < m_nf; ++c) m_freqs[c] = info.fh - (m_flipped ? (m_nf - 1 - c) : c) * df;

    spdlog::info("TEL: host {} ({}), {} beams from beam {}, {} channels, {:.3f}-{:.3f} MHz, "
                 "dt = {:g} s, {}.",
                 info.hostid, info.hostname, m_nbeams, m_beam0, m_nf, info.fl, info.fh, m_dt,
                 m_flipped ? "band to be flipped" : "band not flipped");

    /** The FRB header is the TEL header, with the band flipped if the data are. **/
    m_hdr = std::make_unique<shazam::BeamHeaderType>();
    std::memcpy(m_hdr.get(), m_tel.hdrptr(), sizeof(shazam::BeamHeaderType));
    if (m_flipped) shazam::flipband(m_hdr.get());
    m_frb = std::make_unique<shazam::FRBRing>(*m_hdr, cfg.shm.frbhdr, cfg.shm.frbbuf);
    shazam::BeamBufferType* buf = m_frb->bufptr();
    buf->active = 1;
    buf->empty = 1;
    buf->flag = 0;
    buf->curblk = 0;
    buf->currec = 0;
    spdlog::info("FRB: {} blocks of {} samples per beam, {:.2f} GB.", m_frb->maxblks(),
                 m_frb->blksamps(), m_frb->shmsize() / 1e9);

    /** Per-thread work space. **/
    int nthreads = std::max(1, cfg.run.threads);
    for (int t = 0; t < nthreads; ++t) {
      m_rfi.push_back(std::make_unique<RFI>(cfg.rfi, NSAMP, m_nf, m_dt));
      m_in.emplace_back((size_t)NSAMP * m_nf);
      m_out.emplace_back((size_t)NSAMP * m_nf);
      m_mu.emplace_back(m_nf);
      m_sigma.emplace_back(m_nf);
    }

    /** Debug dumps of chosen beams. **/
    for (int g : cfg.run.dumpbeams) {
      if (g < m_beam0 || g >= m_beam0 + m_nbeams || cfg.run.dump.empty()) continue;
      auto f = std::make_unique<std::ofstream>(cfg.run.dump + ".beam" + std::to_string(g) + ".raw",
                                               std::ios::binary);
      if (!*f) throw std::runtime_error("Cannot open the dump file for beam " + std::to_string(g));
      m_dumps.emplace_back(g - m_beam0, std::move(f));
    }

    /** Ares starts from the latest record. **/
    m_recnum = m_tel.currec();
    m_dataseq = m_tel.rec(m_recnum).rec_seq;

    if (cfg.inject.enabled) setupinjection();
  }

  Pipeline::~Pipeline() = default;

  void Pipeline::setupinjection() {
    const shazam::HeaderInfo& info = m_tel.info();
    const InjectConfig& inj = m_cfg.inject;

    /** Beam mode. **/
    BeamMode mode = BeamMode::PC;
    std::string name = inj.mode == "auto" ? info.beammode : inj.mode;
    if (!parsemode(name, mode)) {
      spdlog::warn("Beam mode '{}' has no beam model; modelling the beams as PA.", name);
      mode = BeamMode::PA;
    }

    /** Antennas, and the radiometer noise per sample and channel. **/
    unsigned mask = info.antmaskpol1 & ((1u << 30) - 1);
    int nants = (int)std::bitset<32>(mask).count();
    if (nants < 1) throw std::runtime_error("The TEL header lists no antennas: cannot inject.");
    double fc = 0.5 * (info.fh + info.fl);
    double tsys = inj.tsys, gain = inj.gain, dtsys, dgain;
    if (banddefaults(fc, dtsys, dgain)) {
      if (!(tsys > 0)) tsys = dtsys;
      if (!(gain > 0)) gain = dgain;
    }
    if (!(tsys > 0) || !(gain > 0))
      throw std::runtime_error("No default Tsys or gain for this band: set inject.tsys and inject.gain.");
    double geff = gain * nants;                                            // PA.
    if (mode == BeamMode::PC) geff = gain * std::sqrt((double)nants * (nants - 1));  // Cross terms.
    if (mode == BeamMode::IA) geff = gain * std::sqrt((double)nants);
    m_sigjy = tsys / (geff * std::sqrt(inj.npol * m_dt * std::fabs(info.df) * 1e6));
    spdlog::info("Injection: {} beams, {} antennas, Tsys = {} K, G = {} K/Jy, "
                 "noise = {:.4g} Jy per sample per channel.",
                 name, nants, tsys, gain, m_sigjy);

    /** Every beam's position, from the header (radians, as TGC writes them). **/
    const shazam::BeamSteeringType& steer = m_tel.hdrptr()->BeamGenHdr.BeamSteeringParams;
    int ntotal = std::max(steer.nSteeringBeams, m_beam0 + m_nbeams);
    ntotal = std::min(ntotal, (int)shazam::MAX_BM_STEER);
    for (int b = 0; b < ntotal; ++b) {
      m_beamra.push_back(steer.RA[b]);
      m_beamdec.push_back(steer.DEC[b]);
    }
    m_model = std::make_unique<BeamModel>(mode, mask, info.ra, info.dec);

    /** Resolve where and when each burst is. **/
    double tref = comm::broadcast(m_tel.unixtime(m_recnum));
    for (const auto& bc : m_cfg.bursts) {
      Pending p;
      p.cfg = bc;
      p.t0 = std::isnan(bc.spec.toffset) ? bc.spec.t0 : tref + bc.spec.toffset;
      if (bc.position.absolute) {
        p.ra = bc.position.ra;
        p.dec = bc.position.dec;
      } else {
        int b = bc.position.beam;
        if (b >= (int)m_beamra.size())
          throw std::runtime_error("Burst '" + bc.spec.name + "' refers to beam "
                                   + std::to_string(b) + ", which the header does not have.");
        lm2sky(m_beamra[b], m_beamdec[b], bc.position.dl * ARCSEC, bc.position.dm * ARCSEC, p.ra,
               p.dec);
      }
      m_bursts.push_back(std::move(p));
    }
    std::sort(m_bursts.begin(), m_bursts.end(),
              [](const Pending& a, const Pending& b) { return a.t0 < b.t0; });

    /** Each rank keeps its own record of what it injected. **/
    std::string path = inj.truth;
    size_t at = path.find("{rank}");
    if (at != std::string::npos) path.replace(at, 6, std::to_string(m_rank));
    else if (m_nranks > 1) path += "." + std::to_string(m_rank);
    m_truth.open(path);
    if (!m_truth) throw std::runtime_error("Cannot open the injection record " + path);
    m_truth << "name,host,beam,t0,ra,dec,dm,fluence,gain,peaksnr,snr\n";
    spdlog::info("Injection: {} bursts scheduled; writing what was injected to {}.",
                 m_bursts.size(), path);
  }

  void Pipeline::computegains(Pending& p, double now, long blk) {
    p.gains.assign(m_nbeams, {});
    std::vector<float> g;
    for (int b = 0; b < m_nbeams; ++b) {
      int gb = m_beam0 + b;
      m_model->gains(now, p.ra, p.dec, m_beamra[gb], m_beamdec[gb], m_freqs, g);
      if (*std::max_element(g.begin(), g.end()) >= m_cfg.inject.gmin) p.gains[b] = g;
    }
    p.gainblk = blk;
  }

  void Pipeline::writetruth(const Pending& p) {
    const Burst& burst = *p.burst;
    for (int b = 0; b < m_nbeams; ++b) {
      if (p.gains[b].empty()) continue;
      double peak = 0.0, sumsq = 0.0;
      for (int c = 0; c < m_nf; ++c) {
        double g = p.gains[b][c];
        for (float v : burst.channel(c).values) {
          double s = v * g / m_sigjy;
          peak = std::max(peak, s);
          sumsq += s * s;
        }
      }
      m_truth << fmt::format("{},{},{},{:.6f},{:.9f},{:.9f},{},{:.6g},{:.6g},{:.6g},{:.6g}\n",
                             p.cfg.spec.name, m_tel.info().hostid, m_beam0 + b, p.t0, p.ra, p.dec,
                             p.cfg.spec.dm, burst.fluence(), p.gains[b][m_nf / 2], peak,
                             std::sqrt(sumsq));
    }
    m_truth.flush();
  }

  void Pipeline::schedule(double now, unsigned seq) {
    long blk0 = (long)seq * NSAMP;
    for (auto& p : m_bursts) {
      if (p.done) continue;
      if (!p.burst) {
        if (p.t0 > now + m_cfg.inject.lookahead + NSAMP * m_dt) break;  // Sorted by t0.
        /** Place the burst on the absolute sample grid, using this block's timestamp. **/
        double p0 = (double)blk0 + (p.t0 - now) / m_dt;
        try {
          p.burst = std::make_unique<Burst>(p.cfg.spec, m_freqs, m_dt, p0);
        } catch (const std::exception& e) {
          spdlog::error("Cannot make burst '{}': {}", p.cfg.spec.name, e.what());
          p.done = true;
          continue;
        }
        if (p.burst->end() <= blk0) {
          spdlog::warn("Burst '{}' arrived before this block; skipping it.", p.cfg.spec.name);
          p.burst.reset();
          p.done = true;
          continue;
        }
        computegains(p, now, (long)seq);
        int nbeams = (int)std::count_if(p.gains.begin(), p.gains.end(),
                                        [](const auto& g) { return !g.empty(); });
        spdlog::info("Burst '{}' (DM {}, {:.3g} Jy ms) arrives at block {}, in {} of this "
                     "host's beams.",
                     p.cfg.spec.name, p.cfg.spec.dm, p.burst->fluence(),
                     (long)std::floor(p0 / NSAMP), nbeams);
        writetruth(p);
      } else if ((long)seq - p.gainblk >= m_cfg.inject.regain) {
        computegains(p, now, (long)seq);
      }
    }
  }

  void Pipeline::updatefrb(int rec) {
    shazam::BeamBufferType* buf = m_frb->bufptr();
    const shazam::RecType& r = m_tel.rec(rec);
    if (m_sub == 0) {
      /** A new FRB block starts: publish the one just filled, as Ares does. **/
      if (buf->flag != 0) {
        ++m_frbseq;
        m_frbslot = (m_frbslot + 1) % m_frb->maxblks();
        buf->currec = m_frbslot;
        buf->curblk = m_frbseq;
        buf->empty = 0;
        spdlog::info("FRB block {} done; now writing block {} (slot {}).", m_frbseq - 1, m_frbseq,
                     m_frbslot);
      }
      buf->timestamps[m_frbslot] = r.timestamp_gps;
      buf->nanoseconds[m_frbslot] = r.blk_nano;
      buf->pctime = r.pc_time;
      buf->reftime = (double)m_tel.reftime();
      buf->rectime = r.rec_time;
    }

    /** Keep the FRB header in step with the TEL header, as Ares does. **/
    std::memcpy(m_frb->hdrptr(), m_tel.hdrptr(), sizeof(shazam::BeamHeaderType));
    if (m_flipped) shazam::flipband(m_frb->hdrptr());
  }

  void Pipeline::process(int rec, unsigned seq) {
    const long blk0 = (long)seq * NSAMP;
    const double now = m_tel.unixtime(rec);
    if (m_cfg.inject.enabled) schedule(now, seq);
    updatefrb(rec);

    /** Bursts with signal in this block. **/
    std::vector<const Pending*> active;
    for (const auto& p : m_bursts)
      if (p.burst && !p.done && p.burst->begin() < blk0 + NSAMP && p.burst->end() > blk0)
        active.push_back(&p);

    std::atomic<long> badchans{0}, badsamps{0}, injected{0};
    const int nthreads = (int)m_rfi.size();
    std::exception_ptr failure;

#pragma omp parallel for num_threads(nthreads) schedule(dynamic)
    for (int b = 0; b < m_nbeams; ++b) {
      try {
        const int t = omp_get_thread_num();
        std::vector<int8_t>& in = m_in[t];
        std::vector<uint8_t>& out = m_out[t];
        const int gbeam = m_beam0 + b;
        m_tel.getrec(rec, b, in.data());

        /** Inject, into the data as they are (before RFI mitigation and the band flip). **/
        bool any = false;
        for (const Pending* p : active) any |= !p->gains[b].empty();
        if (any) {
          chanstats(in.data(), NSAMP, m_nf, m_mu[t].data(), m_sigma[t].data());
          Rng rng(streamseed(m_seed, (uint64_t)gbeam, seq, 7));
          long count = 0;
          for (const Pending* p : active) {
            const std::vector<float>& g = p->gains[b];
            if (g.empty()) continue;
            for (int c = 0; c < m_nf; ++c) {
              const ChannelProfile& prof = p->burst->channel(c);
              long n0 = std::max(prof.start, blk0), n1 = std::min(prof.end(), blk0 + NSAMP);
              if (n0 >= n1 || !(g[c] > 0.0f)) continue;
              double scale = g[c] / m_sigjy;
              for (long n = n0; n < n1; ++n) {
                double s = prof.values[n - prof.start] * scale;
                if (!(s > 0.0)) continue;
                int8_t& x = in[(size_t)(n - blk0) * m_nf + c];
                x = bitshift(x, m_mu[t][c], m_sigma[t][c], s, rng);
                ++count;
              }
            }
          }
          injected += count;
        }

        /** RFI mitigation, and the rescale to unsigned 8 bits. **/
        RFIStats stats = m_rfi[t]->run(in.data(), out.data(), streamseed(m_seed, (uint64_t)gbeam, seq, 1));
        badchans += stats.badchans;
        badsamps += stats.badsamps;

        /** Flip the band, so that channel 0 is the highest frequency. **/
        if (m_flipped)
          for (int i = 0; i < NSAMP; ++i) {
            uint8_t* row = out.data() + (size_t)i * m_nf;
            std::reverse(row, row + m_nf);
          }

        m_frb->putsub(m_frbslot, b, m_sub, out.data());
        for (auto& [local, file] : m_dumps)
          if (local == b) file->write((const char*)out.data(), (std::streamsize)out.size());
      } catch (...) {
#pragma omp critical
        failure = std::current_exception();
      }
    }
    if (failure) std::rethrow_exception(failure);

    m_frb->bufptr()->flag = 1;
    m_sub = (m_sub + 1) % FRBSUBS;
    ++m_processed;

    /** Bursts that are over. **/
    for (auto& p : m_bursts)
      if (p.burst && p.burst->end() <= blk0 + NSAMP) {
        spdlog::info("Burst '{}' fully injected.", p.cfg.spec.name);
        p.burst.reset();
        p.gains.clear();
        p.done = true;
      }

    spdlog::debug("Block {}: {:.1f} channels zapped per beam, {} samples patched, {} samples "
                  "injected.",
                  seq, (double)badchans / m_nbeams, (long)badsamps, (long)injected);
  }

  Pipeline::Status Pipeline::step() {
    if (m_tel.acqover()) {
      spdlog::info("The acquisition is over.");
      return Status::STOP;
    }

    /** If processing has fallen a ring's worth behind, jump ahead (as Ares does). **/
    unsigned last = m_tel.lastseq();
    if (last > m_dataseq + MAXRECS - 1) {
      unsigned next = last - MAXRECS + 1;
      spdlog::warn("Processing lagged behind: expected block {}, latest is {}; jumping to {}.",
                   m_dataseq, last, next);
      m_dataseq = next;
      m_recnum = wrap((long)m_tel.recind() - MAXRECS + 1);
    }

    /** Find the record holding the next block, or wait for it. **/
    for (int tries = 0;; ++tries) {
      const shazam::RecType& r = m_tel.rec(m_recnum);
      if (r.rec_flag & shazam::Marked) return Status::WAIT;
      if (r.rec_seq >= m_dataseq) break;
      if (tries >= MAXRECS) return Status::WAIT;  // Nothing newer yet (Ares would spin here).
      m_recnum = wrap(m_recnum + 1);
    }
    const shazam::RecType& r = m_tel.rec(m_recnum);
    if (r.rec_seq > m_dataseq) {
      spdlog::warn("Block {} is missing.", m_dataseq);
      ++m_dataseq;
      return Status::SKIP;
    }
    if (!(r.rec_flag & shazam::GoodData)) {
      spdlog::warn("Bad data in block {} (flag {:#x}).", m_dataseq, r.rec_flag);
      ++m_dataseq;
      return Status::SKIP;
    }

    auto start = std::chrono::steady_clock::now();
    process(m_recnum, m_dataseq);
    double took = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    spdlog::debug("Block {} (record {}) took {:.3f} s of {:.3f} s.", m_dataseq, m_recnum, took,
                  NSAMP * m_dt);

    ++m_dataseq;
    m_recnum = wrap(m_recnum + 1);
    return Status::DONE;
  }

  int Pipeline::run(volatile std::sig_atomic_t& stop) {
    long target = m_cfg.run.duration > 0 ? std::lround(m_cfg.run.duration / (NSAMP * m_dt)) : -1;
    while (true) {
      Status status = Status::WAIT;
      if (!stop) status = step();
      bool finished = stop || status == Status::STOP || (target > 0 && m_processed >= target);
      /** Stop together: a rank that left would leave the others waiting at the barrier. **/
      if (comm::anyof(finished)) break;
      if (status == Status::WAIT) std::this_thread::sleep_for(std::chrono::milliseconds(100));
      comm::barrier();
    }
    spdlog::info("Processed {} blocks ({:.1f} s of data).", m_processed, m_processed * NSAMP * m_dt);
    return 0;
  }
}  // namespace arachne
