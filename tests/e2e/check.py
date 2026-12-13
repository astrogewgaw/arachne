"""
Check what arachne wrote into the FRB ring buffer against what it says it injected.

Usage: python check.py injections.csv [frbhdrkey frbbufkey]

For every burst in the injection record, and every beam of this host, this reads the FRB
ring buffer with shazam, dedisperses the beam at the burst's DM, and measures the S/N with
a boxcar search around the expected arrival time. Where arachne predicted an S/N above 10,
the recovered S/N must be within a factor of the prediction (RFI mitigation, the boxcar,
and the 8-bit output all cost a little). The exit status is 1 if any check fails.
"""

import csv
import sys
from pathlib import Path

import numpy as np
import shazam

KDM = 1.0 / 2.41e-4
WIDTHS = (1, 2, 3, 4, 6, 8, 12, 16)
SEARCH = 64  # Samples either side of the expected arrival.
MINSNR = 10.0
LOW, HIGH = 0.6, 1.25


def dedisperse(data: np.ndarray, freqs: np.ndarray, dm: float, dt: float) -> np.ndarray:
    """Normalise each channel, shift it by its dispersion delay, and sum over channels."""
    med = np.median(data, axis=0)
    std = np.std(data, axis=0)
    std[std == 0] = 1.0
    norm = (data - med) / std
    delays = np.round(KDM * dm * (freqs**-2 - freqs.max() ** -2) / dt).astype(int)
    series = np.zeros(data.shape[0] - delays.max())
    for c, d in enumerate(delays):
        series += norm[d : d + series.size, c]
    return series / np.sqrt(len(freqs))


def boxcar(series: np.ndarray, centre: int) -> tuple[float, int]:
    """Best boxcar S/N (and width) near `centre`, against the noise away from it."""
    lo, hi = max(0, centre - SEARCH), min(series.size, centre + SEARCH)
    off = np.concatenate([series[: max(0, lo - 200)], series[hi + 200 :]])
    mad = np.median(np.abs(off - np.median(off))) * 1.4826
    base = np.median(off)
    best, bestw = -np.inf, 0
    for w in WIDTHS:
        kernel = np.ones(w) / np.sqrt(w)
        conv = np.convolve(series[lo:hi] - base, kernel, mode="valid")
        if conv.size and conv.max() / mad > best:
            best, bestw = float(conv.max() / mad), w
    return best, bestw


def main() -> int:
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    keys = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (3031, 3032)
    frb = shazam.FRBRing(*keys)
    blocks = [s for s in range(frb.curblk + 1) if frb.available(s)]
    if not blocks:
        print("No complete FRB blocks.")
        return 1
    s0, s1 = blocks[0], blocks[-1]
    tstart = frb.unixtime(s0 % frb.maxblks)
    dt, nf = frb.dt, frb.nf
    # After arachne's flip, channel 0 is the top of the band.
    freqs = frb.fh - abs(frb.df) * np.arange(nf)
    beam0 = frb.beamid * frb.nbeamspernode
    data = [frb.getblks(b, s0, s1).astype(np.float32) for b in range(frb.nbeamspernode)]
    print(
        f"FRB blocks {s0}-{s1}, {nf} channels, {frb.nbeamspernode} beams from {beam0}."
    )

    with Path(sys.argv[1]).open() as f:
        rows = list(csv.DictReader(f))
    failures = 0
    for name in dict.fromkeys(r["name"] for r in rows):
        mine = {int(r["beam"]): r for r in rows if r["name"] == name}
        first = next(iter(mine.values()))
        dm, t0 = float(first["dm"]), float(first["t0"])
        centre = round((t0 - tstart) / dt)
        print(f"\n{name}: DM {dm}, at sample {centre}")
        print("  beam  gain     predicted  recovered  width")
        for b in range(frb.nbeamspernode):
            series = dedisperse(data[b], freqs, dm, dt)
            snr, width = boxcar(series, centre)
            row = mine.get(beam0 + b)
            predicted = float(row["snr"]) if row else 0.0
            gain = float(row["gain"]) if row else 0.0
            verdict = ""
            if predicted > MINSNR:
                ok = LOW * predicted <= snr <= HIGH * predicted
                verdict = "ok" if ok else "FAIL"
                failures += not ok
            elif snr > MINSNR:
                verdict = "FAIL (unexpected signal)"
                failures += 1
            print(
                f"  {beam0 + b:4d}  {gain:7.4f}  {predicted:9.1f}  {snr:9.1f}  {width:5d}"
                f"  {verdict}"
            )
    print(f"\n{'All checks passed.' if not failures else f'{failures} checks failed.'}")
    return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
