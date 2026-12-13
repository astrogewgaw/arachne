#include "arachne/log.hpp"

#include <spdlog/sinks/basic_file_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/spdlog.h>

#include <memory>
#include <vector>

namespace arachne {
  void setuplog(int rank, const std::string& path, bool verbose) {
    auto level = verbose ? spdlog::level::debug : spdlog::level::info;
    std::vector<spdlog::sink_ptr> sinks;

    auto terminal = std::make_shared<spdlog::sinks::stderr_color_sink_mt>();
    terminal->set_level(rank == 0 ? level : spdlog::level::err);
    sinks.push_back(terminal);

    if (!path.empty()) {
      std::string name = path;
      size_t at = name.find("{rank}");
      if (at != std::string::npos) name.replace(at, 6, std::to_string(rank));
      auto file = std::make_shared<spdlog::sinks::basic_file_sink_mt>(name);
      file->set_level(level);
      sinks.push_back(file);
    }

    auto logger = std::make_shared<spdlog::logger>("arachne", sinks.begin(), sinks.end());
    logger->set_level(level);
    logger->set_pattern("%Y-%m-%d %H:%M:%S.%e [" + std::to_string(rank) + "] %^%-5l%$ %v");
    logger->flush_on(spdlog::level::info);
    spdlog::set_default_logger(logger);
  }
}  // namespace arachne
