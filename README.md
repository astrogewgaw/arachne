<div align="center">

```
 ▄▀▄ █▀▄ ▄▀▄ ▄▀▀ █▄█ █▄ █ ██▀
 █▀█ █▀▄ █▀█ ▀▄▄ █ █ █ ▀█ █▄▄
```

**Weaver of SPOTLIGHT data.**

</div>

arachne sits between SPOTLIGHT's beamformer and its search pipeline, on each beam host. It reads
the multi-beam **TEL** ring buffer, **injects simulated bursts** into every beam they reach,
**mitigates RFI**, **flips the band** if needed, and writes the multi-beam **FRB** ring buffer.
It does what [Ares](https://github.com/nsmspotlight/Ares) does, and adds injection.

- I/O goes through [shazam](https://github.com/astrogewgaw/shazam).
- RFI mitigation is a port of [STRIPE](https://github.com/RaghavWani/STRIPE), itself adapted from
  `filtool` in [PulsarX](https://github.com/ypmen/PulsarX), with STRIPE's quirks fixed (see below).
- Bursts are generated like [will](https://github.com/josephwkania/will)'s `GaussPulse`, and
  placed on the sky: a beam model after gmrtbeam gives each burst's strength in every beam.
- Injection uses the bit-shift method of [`derivation.tex`](derivation.tex), which works on the
  quantised data directly.

## Per block, per beam

For each TEL record (800 samples, 1.048576 s), arachne runs these steps for each beam, in
parallel over beams:

1. Copy the beam's samples. They are **signed** 8-bit integers. Ares read them as unsigned and
   added 64, which corrupts every negative sample.
2. Inject every burst due in this block, into the data as recorded (before RFI mitigation, so
   that injections test whether real bursts survive it).
3. Mitigate RFI: SKF, equalisation and baseline filter (optionally the patch filter first), then
   rescale to unsigned 8 bits with mean 64 and standard deviation 3.
4. Flip the band if the header's `net_sign` is −1, so that channel 0 is the top of the band.
5. Write the result into the FRB ring buffer, where 32 records make one block.

The record bookkeeping (lagging, missing and bad records, and FRB block publication) follows
Ares's `process_acq`. The FRB header is the TEL header, band-flipped when the data are.

## Building

arachne needs CMake ≥ 3.21, a C++17 compiler with OpenMP, and (by default) MPI. It fetches
spdlog, toml++, and doctest (for tests). It uses an installed shazam if CMake can find one,
else a shazam checkout next to arachne (`../shazam`, or set `ARACHNE_SHAZAM_DIR`), else it
fetches shazam's `dev` branch.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # -DARACHNE_MPI=OFF to build without MPI
cmake --build build -j
```

This builds `arachne` and `arachne-sim`, a simulator that writes a fake TEL ring buffer.

## Running

As with Ares, run one MPI rank per beam host:

```bash
mpirun -np 16 -rankfile beam_host_twostage_16nodes.list --bind-to none \
  ./arachne -c config.toml -b bursts.toml
```

Use `--bind-to none`, or bind each rank to enough cores. By default, Open MPI binds a rank to one
core, and then all of a host's beams share it. arachne warns at startup if this happens.

| Option | Meaning |
| --- | --- |
| `-c, --config` | Configuration file. See [`assets/config.toml`](assets/config.toml) for every key and its default. |
| `-b, --bursts` | Bursts to inject, added to any the configuration gives. See [`assets/bursts.toml`](assets/bursts.toml). |
| `-d, --duration` | Seconds of data to process (0: until the acquisition stops). |
| `-s, --seed` | Seed for all random numbers, which makes runs reproducible (0: from the clock). |
| `-t, --threads` | OpenMP threads per rank. |
| `--no-rfi`, `--no-inject` | Turn either off. |
| `-v, --verbose` | Log every block, with its timing. |

### Bursts

Each `[[burst]]` needs:

- **A time:** `t0` (UTC string or Unix time), `mjd`, or `toffset` (seconds after arachne starts;
  every rank uses rank 0's start).
- **A place:** `ra`/`dec`, in the same frame as the beam positions in the header (apparent, of
  date); or `beam` (a global beam index, i.e. host × beams per host + beam) with an optional
  `offset = [dl, dm]` in arcsec.
- **A size:** `fluence` (band-averaged, Jy ms) or `flux` (band-averaged peak after dedispersion,
  Jy).

The shape is either `width` (FWHM, s) for a broadband Gaussian, or one or more
`[[burst.component]]` tables, as in will's `GaussPulse`. Bursts can also have scattering,
intra-channel smearing, a spectral index and scintillation. Bursts are generated just before they
arrive, and stored channel by channel, so long dispersion sweeps cost little memory and cross
block boundaries correctly.

**What was injected:** each rank writes `inject.truth` (default `injections.csv`, with `{rank}`
substituted). It has one row per burst per beam that sees it, with the beam's response at the
band centre, the peak S/N per sample, and the optimal (matched-filter) S/N.

### The beam model

A burst's strength in a beam is the beam's power response at the burst's position, channel by
channel:

- **PA:** `|Σ_k e^{2πi u_k·(s − s₀)}|² / N²`.
- **PC:** the cross terms only, `(PA·N² − N)/(N² − N)`, clipped at 0.
- **IA:** the primary beam alone.

PA and PC are multiplied by the primary beam (the AIPS PBCOR polynomial of the band) about the
pointing centre. Antennas come from the header's antenna mask, and the hour angle from the
block's GPS time (mean sidereal time). The mode comes from the header unless `inject.mode` says
otherwise. The noise per sample and channel is the radiometer equation, with `Tsys` and the
antenna gain from a per-band table (`inject.tsys`, `inject.gain` to override) and the effective
gain `G N` (PA), `G √(N(N−1))` (PC) or `G √N` (IA).

## Changes from STRIPE and Ares

These fix bugs or quirks in STRIPE's `stripe.c` and the copy in Ares:

- **Signed input.** TEL samples are read as `int8` with no offset, not as `uint8` plus 64.
- **Patch filter.** A `continue` that always fired left the fill mean and variance at zero, so
  flagged samples were filled with zeros. They now come from the unflagged samples. The filter
  logs a kill count instead of printing every flagged sample.
- **SKF autocorrelation.** The lag-1 sum started with `v₀·v₀`; it now starts at sample 1, and is
  divided by the number of pairs.
- **SKF quartiles.** These come from one ordering of the data, not two sorts in opposite
  directions.
- **Constant channels.** These are zapped and kept out of the IQR, instead of entering it with a
  `FLT_MAX` sentinel.
- **Running median.** It is exact, including for repeated values. The old heap matched outgoing
  samples by float equality, so it could remove the wrong one. The window is now handled correctly
  at the block edges and when it is larger than the block.
- **Baseline fit.** If the fit is degenerate (a flat baseline), the channel mean is subtracted,
  instead of nothing.
- **Fill noise.** It is seeded per run, beam and block, so runs can be reproduced. STRIPE seeded it
  from the clock.
- **Accumulation.** Each beam is processed in one thread, so Ares's per-thread partial sums and
  Kahan merges aren't needed. Sums are accumulated in double precision throughout.

From Ares, arachne also changes:

- **Waiting for data.** Ares spins without sleeping when no newer record exists; arachne waits.
- **Missing and bad records.** These are logged, then skipped as in Ares.
- **Stopping.** All ranks stop together, so a rank that finishes cannot leave the others waiting
  at the barrier.

## Testing

```bash
cmake -S . -B build -DARACHNE_TESTS=ON && cmake --build build -j && ./build/arachne_tests
```

The unit tests check the following:

- **RFI stages.** Bad channels, dropped spectra and baseline drifts are removed. The running median
  is checked against brute force. The output has mean 64 and standard deviation 3. Runs are
  reproducible.
- **Injection.** Level transitions are checked against `derivation.tex`'s closed forms by χ², and
  the mean shift against direct quantisation.
- **Bursts.** They match fixtures made with will itself (`tests/data/makewill.py`).
- **Beam model.** It matches fixtures made with gmrtbeam (`tests/data/makegmrtbeam.py`) to 4×10⁻⁴.
- **Configuration.** Valid files parse, and mistakes are rejected.

The end-to-end test runs `arachne-sim`, then arachne on its ring buffer (private keys 3050/3034
and 3031/3032). It then checks, with shazam's Python module, that each injected burst is recovered
in each beam at close to the S/N arachne predicted:

```bash
PYTHONPATH=/path/to/shazam/python/package tests/e2e/run.sh build python3 [--flipped] [--rfi]
LAUNCH="mpirun -np 1 --bind-to none" tests/e2e/run.sh build python3   # under MPI
```

## Things to confirm on site

- **Beam positions.** `BeamSteeringParams.RA/DEC` are taken to be in radians, in the same frame as
  the pointing (`ScanTab[0].source.ra_app/dec_app`).
- **Beam type and Stokes.** The header's `BeamType[0]` and `NStokes[0]` are taken to describe this
  host's beams. shazam used to index them by host ID, past the end of the arrays.
- **Timestamps.** `rec[r].timestamp_gps` is taken as the time of the record's first sample.
- **Raw noise.** The bit-shift injection estimates each channel's noise from the block itself
  (median, and the 16–84% range), with one level per count.
