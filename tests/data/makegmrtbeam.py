"""
Make reference beam responses with gmrtbeam for arachne's tests.

Usage: python makegmrtbeam.py /path/to/gmrtbeam [outdir]

gmrtbeam is imported from the `src` directory of a clone. This writes `gmrtbeam.txt`: a
header line `mask ra0 dec0 unixtime`, then one line per response,
`mode f l m l0 m0 response`, with frequencies in MHz, offsets in arcsec, and the response
peak-normalised and multiplied by the primary beam (gmrtbeam's `pbcorr`).
"""

import importlib
import sys
from pathlib import Path
from typing import Any

import numpy as np

MASK = 0b111111000001110001111111111111  # 22 antennas: the core and parts of each arm.
RA0 = 1.2345  # Apparent RA of the pointing (radians).
DEC0 = 0.4321  # Apparent DEC of the pointing (radians).
UNIXTIME = 1765612800.0  # 2025-12-13T08:00:00Z.
FREQS = (350.0, 650.0)
MODES = ("PA", "PC", "IA")


def offsets(rng: np.random.Generator) -> list[tuple[float, float, float, float]]:
    """Source and steering offsets (arcsec): near beam centres, sidelobes, and far out."""
    rows: list[tuple[float, float, float, float]] = [(0.0, 0.0, 0.0, 0.0)]
    for scale, steer in ((3.0, 0.0), (20.0, 30.0), (120.0, 200.0), (900.0, 600.0)):
        for _ in range(6):
            l0, m0 = rng.uniform(-steer, steer, 2) if steer else (0.0, 0.0)
            dl, dm = rng.normal(0.0, scale, 2)
            rows.append((float(l0 + dl), float(m0 + dm), float(l0), float(m0)))
    return rows


def main() -> None:
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    sys.path.insert(0, str(Path(sys.argv[1]) / "src"))
    core: Any = importlib.import_module("gmrtbeam.core")
    outdir = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).parent

    rng = np.random.default_rng(2026)
    rows = offsets(rng)
    lines = [f"{MASK} {RA0!r} {DEC0!r} {UNIXTIME!r}"]
    for mode in MODES:
        for f in FREQS:
            beam = core.GMRTBeam.from_tgc(
                MASK,
                RA0,
                DEC0,
                f,
                UNIXTIME,
                frame="apparent",
                mode=core.BeamMode[mode],
                pbcorr=True,
            )
            for l, m, l0, m0 in rows:
                value = float(beam.response(l, m, steer=(l0, m0)))
                lines.append(f"{mode} {f!r} {l!r} {m!r} {l0!r} {m0!r} {value!r}")
    (outdir / "gmrtbeam.txt").write_text("\n".join(lines) + "\n")
    print(f"{len(lines) - 1} responses")


if __name__ == "__main__":
    main()
