#include <omp.h>
#include <sched.h>
#include <spdlog/spdlog.h>

#include <CLI11.hpp>
#include <csignal>
#include <exception>
#include <string>

#ifdef ARACHNE_USE_MPI
#  include <mpi.h>
#endif

#include "arachne/config.hpp"
#include "arachne/log.hpp"
#include "arachne/pipeline.hpp"

namespace {
  volatile std::sig_atomic_t stopping = 0;
  void onsignal(int) { stopping = 1; }
}  // namespace

int main(int argc, char* argv[]) {
  CLI::App app{
      "\n"
      "\033[1m ▄▀▄ █▀▄ ▄▀▄ ▄▀▀ █▄█ █▄ █ ██▀\033[m\n"
      "\033[1m █▀█ █▀▄ █▀█ ▀▄▄ █ █ █ ▀█ █▄▄\033[m\n"
      "\n"
      "\033[1mWeaver of SPOTLIGHT data.\033[m\n"
      "Reads the TEL ring buffer, injects simulated bursts, mitigates\n"
      "RFI, flips the band if needed, and writes the FRB ring buffer.\n"
      "\033[1mCode: \033[4mhttps://github.com/astrogewgaw/arachne.\033[m"};
  argv = app.ensure_utf8(argv);

  std::string cfgpath, burstpath;
  double duration = -1.0;
  long long seed = -1;
  int threads = 0;
  bool norfi = false, noinject = false, verbose = false;
  app.add_option("-c,--config", cfgpath, "Configuration file (TOML).")->check(CLI::ExistingFile);
  app.add_option("-b,--bursts", burstpath, "Bursts to inject (TOML), added to the config's.")
      ->check(CLI::ExistingFile);
  app.add_option("-d,--duration", duration, "Seconds of data to process (0: until it stops).");
  app.add_option("-s,--seed", seed, "Seed for all random numbers (0: from the clock).");
  app.add_option("-t,--threads", threads, "OpenMP threads.");
  app.add_flag("--no-rfi", norfi, "Only rescale the data; no RFI mitigation.");
  app.add_flag("--no-inject", noinject, "Inject nothing.");
  app.add_flag("-v,--verbose", verbose, "Log every block.");
  CLI11_PARSE(app, argc, argv);

  int rank = 0, nranks = 1;
#ifdef ARACHNE_USE_MPI
  int provided = 0;
  MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nranks);
#endif

  int code = 0;
  try {
    arachne::Config cfg = cfgpath.empty() ? arachne::Config{} : arachne::loadconfig(cfgpath);
    if (!burstpath.empty()) {
      auto more = arachne::loadbursts(burstpath);
      cfg.bursts.insert(cfg.bursts.end(), more.begin(), more.end());
      cfg.inject.enabled = true;
    }
    if (duration >= 0) cfg.run.duration = duration;
    if (seed >= 0) cfg.run.seed = (uint64_t)seed;
    if (threads > 0) cfg.run.threads = threads;
    if (norfi) cfg.rfi.enabled = false;
    if (noinject) cfg.inject.enabled = false;
    if (cfg.inject.enabled && cfg.bursts.empty()) cfg.inject.enabled = false;
    cfg.run.verbose |= verbose;

    arachne::setuplog(rank, cfg.run.log, cfg.run.verbose);
    spdlog::info("arachne, rank {} of {}, {} threads.", rank, nranks, cfg.run.threads);

    /** As in Ares: parallelism is across beams, so the RFI stages run single-threaded. **/
    omp_set_max_active_levels(1);
    omp_set_num_threads(cfg.run.threads);

    /** mpirun binds each rank to one core by default, which serialises all the threads. **/
    cpu_set_t cpus;
    if (sched_getaffinity(0, sizeof(cpus), &cpus) == 0 && CPU_COUNT(&cpus) < cfg.run.threads)
      spdlog::warn("Only {} CPUs are available to this process for {} threads: with mpirun, "
                   "use --bind-to none (or bind each rank to enough cores).",
                   CPU_COUNT(&cpus), cfg.run.threads);

    std::signal(SIGINT, onsignal);
    std::signal(SIGTERM, onsignal);
    arachne::Pipeline pipeline(cfg, rank, nranks);
    code = pipeline.run(stopping);
  } catch (const std::exception& e) {
    spdlog::error("{}", e.what());
    code = 1;
#ifdef ARACHNE_USE_MPI
    MPI_Abort(MPI_COMM_WORLD, code);
#endif
  }

#ifdef ARACHNE_USE_MPI
  MPI_Finalize();
#endif
  return code;
}
