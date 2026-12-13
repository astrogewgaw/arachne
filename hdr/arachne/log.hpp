#ifndef ARACHNE_LOG_HPP
#define ARACHNE_LOG_HPP

#include <string>

namespace arachne {
  /**
   * Set up spdlog's default logger. Rank 0 logs to the terminal (other ranks only report
   * errors there); every rank also logs to `path` if it is not empty, with "{rank}" in it
   * replaced by the rank. Debug messages are shown only if `verbose`.
   */
  void setuplog(int rank, const std::string& path, bool verbose);
}  // namespace arachne

#endif
