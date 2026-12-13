"""
Make reference bursts with will for arachne's tests.

will (https://github.com/josephwkania/will) is imported directly from a clone of its
repository. Its heavy dependencies (jess, your, rich), which are not used by
`GaussPulse.expected_pulse`, are stubbed out, so only numpy and scipy are needed.

Usage: python makewill.py /path/to/will [outdir]

For each case, this writes `<name>.txt` (one `key value` pair per line) and `<name>.f64`
(the expected pulse: float64, samples x channels, C order).
"""

import importlib
import sys
import types
from pathlib import Path
from typing import Any

import numpy as np

KDM = 4148808.0 / 1000  # will's dispersion constant (s MHz^2 cm^3 / pc).


def stubwill(root: Path) -> types.ModuleType:
    """Import will.create from a clone, with its unused dependencies stubbed."""

    def stub(name: str, **attrs: Any) -> None:
        module = types.ModuleType(name)
        for key, value in attrs.items():
            setattr(module, key, value)
        sys.modules[name] = module

    def unused(*_args: Any, **_kwargs: Any) -> None:
        raise NotImplementedError

    stub("jess")
    stub(
        "jess.calculators",
        accumulate=unused,
        to_dtype=unused,
        median_abs_deviation_med=unused,
    )
    stub("jess.dispersion", dedisperse=unused, delay_lost=unused)
    stub("jess.fitters", median_fitter=unused)
    stub("your", Your=object, Writer=object)
    stub("rich")
    stub("rich.progress", track=unused)
    sys.path.insert(0, str(root))
    return importlib.import_module("will.create")


CASES: dict[str, dict[str, Any]] = {
    "simple": {
        "nchan": 64,
        "fh": 500.0,
        "bw": 200.0,
        "tsamp": 1.31072e-3,
        "dm": 50.0,
        "tau": 0.0,
        "spectral_index": 0.0,
        "nscint": 0,
        "phi": 0.0,
        "dmsmear": False,
        "components": [(1.0, 2e-3, 1e6, 400.0, 0.0, 0.0)],
    },
    "complex": {
        "nchan": 48,
        "fh": 750.0,
        "bw": 200.0,
        "tsamp": 1.31072e-3,
        "dm": 120.0,
        "tau": 3.0,
        "spectral_index": -1.5,
        "nscint": 2,
        "phi": 0.3,
        "dmsmear": False,
        "components": [
            (1.0, 1.5e-3, 40.0, 680.0, 0.4, 0.0),
            (0.6, 1.0e-3, 30.0, 620.0, 0.0, 6e-3),
        ],
    },
    "smeared": {
        "nchan": 16,
        "fh": 500.0,
        "bw": 200.0,
        "tsamp": 1.31072e-3,
        "dm": 300.0,
        "tau": 0.0,
        "spectral_index": 0.0,
        "nscint": 0,
        "phi": 0.0,
        "dmsmear": True,
        "components": [(1.0, 0.5e-3, 1e6, 400.0, 0.0, 0.0)],
    },
}


def main() -> None:
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    create = stubwill(Path(sys.argv[1]))
    outdir = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).parent

    for name, case in CASES.items():
        nchan, fh, bw = case["nchan"], case["fh"], case["bw"]
        df = bw / nchan
        # Descending, as SPOTLIGHT's band is after a flip.
        freqs = fh - df * np.arange(nchan)
        comps = np.asarray(case["components"], dtype=float)
        pulse = create.GaussPulse(
            relative_intensities=comps[:, 0],
            sigma_times=comps[:, 1],
            sigma_freqs=comps[:, 2],
            center_freqs=comps[:, 3],
            pulse_thetas=comps[:, 4],
            offsets=comps[:, 5],
            dm=case["dm"],
            tau=case["tau"],
            chan_freqs=freqs,
            tsamp=case["tsamp"],
            spectral_index_alpha=case["spectral_index"],
            nscint=case["nscint"],
            phi=case["phi"],
            dm_interchan_smear=case["dmsmear"],
        )
        expected = np.ascontiguousarray(
            pulse.expected_pulse(energy=1.0),
            dtype=np.float64,
        )
        expected.tofile(outdir / f"{name}.f64")

        lines = [
            f"nchan {nchan}",
            f"nsamp {expected.shape[0]}",
            f"fh {fh}",
            f"bw {bw}",
            f"tsamp {case['tsamp']}",
            f"dm {case['dm']}",
            f"tau {case['tau'] * case['tsamp']}",
            f"spectral_index {case['spectral_index']}",
            f"nscint {case['nscint']}",
            f"phi {case['phi']}",
            f"dmsmear {int(case['dmsmear'])}",
            f"kdm {KDM}",
            # will keeps the first component's centre here (samples from the start).
            f"origin {float(pulse._time_origin)}",
            f"ncomp {len(comps)}",
        ]
        lines += [f"comp {' '.join(repr(float(v)) for v in comp)}" for comp in comps]
        (outdir / f"{name}.txt").write_text("\n".join(lines) + "\n")
        print(f"{name}: {expected.shape[0]} samples x {nchan} channels")


if __name__ == "__main__":
    main()
