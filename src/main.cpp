#include <fmt/base.h>
#include <shazam/frb.h>

#include <CLI11.hpp>

namespace sz = shazam;

int main(int argc, char* argv[]) {
  CLI::App app{
      "\n"
      "\e[1m ▄▀▄ █▀▄ ▄▀▄ ▄▀▀ █▄█ █▄ █ ██▀\e[m\n"
      "\e[1m █▀█ █▀▄ █▀█ ▀▄▄ █ █ █ ▀█ █▄▄\e[m\n"
      "\n"
      "\e[1mWeaver of SPOTLIGHT data.\e[m\n"
      "\e[1mCode: \e[4mhttps://github.com/astrogewgaw/arachne.\e[m"};
  argv = app.ensure_utf8(argv);
  CLI11_PARSE(app, argc, argv);

  sz::FRBRing ring;
  ring.open(sz::READ);
  ring.read();

  while (true) {
    while (ring.empty());
    while (!ring.active());
  }

  return 0;
}
