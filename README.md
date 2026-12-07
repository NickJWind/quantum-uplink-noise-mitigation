# Noise Mitigation for Satellite Quantum Uplinks

![MATLAB](https://img.shields.io/badge/MATLAB-R2019b%2B-orange)
![Python](https://img.shields.io/badge/Python-3.12%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)
![tests](https://github.com/NickJWind/quantum-uplink-noise-mitigation/actions/workflows/tests.yml/badge.svg)

Simulation code for my UNSW Quantum Engineering honours thesis,
**[Noise Mitigation Strategies for Satellite Quantum Uplinks](docs/thesis.pdf)**
(supervised by Prof. Robert Malaney, 2025).

Satellite links are the only realistic route to global quantum key distribution,
because optical fibre loses about 0.2 dB/km. **Uplinks**, where entangled photons are
sent *up* from ground stations to a satellite, keep the quantum source on the ground
and the payload (satellite) simple. The cost is that the beam crosses the thickest, most turbulent
air first, and stray background photons crowd the few signal photons that arrive.

This project implements a validated analytical model of a dual-station uplink and uses
it to test two **receiver-side, software-only** fixes that need no new hardware:

| Technique | Idea | Headline result |
|---|---|---|
| **Adaptive gating** | A feedback controller re-centres and resizes the detector time window each block to hold a chosen fidelity floor | Holds F ≈ 0.98, or **+22 % success probability** at F ≈ 0.90, relative to a fixed 40 ns gate |
| **Matched filtering** | Correlate photon time tags with the expected wavepacket instead of counting everything in a rectangular window | **Up to +38 % fidelity** *and* **+8–11 % success probability** at the same time, with no narrower gate |

<p align="center">
  <img src="docs/figures/matched_vs_baseline.png" width="95%" alt="Matched filtering vs fixed gate across LEO altitudes">
</p>

*Matched filtering (solid) raises fidelity well above the fixed-gate baseline (dashed) for
every ground-station separation, extending the F ≥ 0.90 range from ~600 km to ~1300 km
altitude for D_G = 300 km. Success probability is unchanged or slightly higher.*

---

## Results

All values are night-time with the Table 3.1 parameters. Each one is checked by the test suite.

**Baseline**: fixed 40 ns gate, h = 200 km, D_G = 300 km → η = 1.58 × 10⁻⁴, F = 0.972.

### Matched filtering vs fixed gate (h = 200 km, thesis Table 4.2)

| D_G (km) | η fixed | η matched | η gain | F fixed | F matched | F gain |
|---:|---:|---:|---:|---:|---:|---:|
| 300  | 1.582 × 10⁻⁴ | 1.752 × 10⁻⁴ | ×1.107 | 0.972 | 0.995 | +2.4 % |
| 600  | 2.459 × 10⁻⁵ | 2.717 × 10⁻⁵ | ×1.105 | 0.941 | 0.987 | +4.9 % |
| 900  | 4.367 × 10⁻⁶ | 4.804 × 10⁻⁶ | ×1.100 | 0.876 | 0.969 | +10.6 % |
| 1200 | 1.034 × 10⁻⁶ | 1.129 × 10⁻⁶ | ×1.091 | 0.770 | 0.933 | +21.2 % |
| 1500 | 3.182 × 10⁻⁷ | 3.434 × 10⁻⁷ | ×1.079 | 0.631 | 0.871 | **+38.0 %** |

### Adaptive gating (h = 200 km, D_G = 300 km, thesis Table 4.1)

| Mode | F_min | Final gate | η | η / η_static | F |
|---|---:|---:|---:|---:|---:|
| Rate      | 0.90 | 200 ns | 1.93 × 10⁻⁴ | **1.22** | 0.902 |
| Balanced  | 0.95 |  80 ns | 1.80 × 10⁻⁴ | 1.14 | 0.952 |
| Quality   | 0.98 |  24 ns | 1.02 × 10⁻⁴ | 0.65 | **0.981** |

<p align="center">
  <img src="docs/figures/adaptive_gating.png" width="95%" alt="Adaptive gating transient for three fidelity floors">
</p>

The controller settles within ~10 blocks. Adaptive gating moves the operating point
*along* the fidelity–throughput trade-off curve, shown below. Matched filtering moves
the curve itself.

<p align="center">
  <img src="docs/figures/gate_tradeoff.png" width="85%" alt="Fidelity and success probability vs gate width">
</p>

---

## Repository layout

```
├── matlab/                     MATLAB implementation (used for the thesis)
│   ├── +uplink/                package: the model, controller and matched filter
│   │   ├── params.m            Table 3.1 parameters + 'optimised' preset
│   │   ├── evaluate.m          η and F for one operating point (static or matched)
│   │   ├── adaptiveGating.m    block-wise adaptive gating controller
│   │   ├── estimateArrival.m   matched-filter arrival-time estimator
│   │   └── ...                 geometry, channel, background, gating, statistics
│   ├── examples/               scripts that reproduce every thesis figure/table
│   ├── tests/UplinkTest.m      matlab.unittest suite against the thesis numbers
│   └── runAll.m                run all examples and tests
├── python/                     Python port with the same API
│   ├── uplink/                 model.py, adaptive.py, matched.py, params.py
│   ├── tests/                  pytest suite, incl. a line-by-line port of the original scripts
│   └── scripts/make_figures.py regenerates docs/figures
└── docs/
    ├── model.md                every equation, mapped to the function that implements it
    ├── thesis.pdf              full thesis
    └── poster.pdf              thesis poster
```

## Quick start

### MATLAB (R2019b or newer, no toolboxes needed)

```matlab
cd matlab
addpath(pwd)

r = uplink.evaluate(200e3, 300e3)                          % fixed 40 ns gate
m = uplink.evaluate(200e3, 300e3, [], 'Receiver', 'matched') % matched filter

h = uplink.adaptiveGating(200e3, 300e3, 0.95, 'Blocks', 100);
plot(h.fidelity)

runAll        % reproduce all thesis results and run the tests
```

### Python

```bash
cd python
pip install -e ".[dev]"
pytest                          # 50 tests
python scripts/make_figures.py  # regenerate the README figures
```

```python
import uplink

base = uplink.evaluate(200e3, 300e3)
mf   = uplink.evaluate(200e3, 300e3, receiver="matched")
print(f"F: {base.fidelity:.3f} -> {mf.fidelity:.3f}")   # F: 0.972 -> 0.995

hist = uplink.run_adaptive_gating(200e3, 300e3, f_min=0.98, n_blocks=100)
print(hist.steady_state())      # {'width': 2.4e-08, 'eta': 1.01e-04, 'fidelity': 0.981}

opt = uplink.Params.optimised() # Appendix B: 1 ns timing, 0.1 nm filter, 3 µrad FOV
```

## The model in brief

A symmetric dual uplink: two ground stations each send one photon of an entangled pair
to a satellite, which performs a Bell-state measurement to entangle the two stations.
The analytical framework of Srikara et al. combines

- **geometry**: slant range from altitude and ground-station separation
- **beam propagation**: diffraction, turbulence-induced beam wander, pointing and tracking error
- **atmospheric extinction** integrated along the curved path
- **background**: dark counts, Earth thermal emission and moonlight (or sunlight in daytime)
- **temporal gating**: the fraction of each Gaussian wavepacket inside the detector window, and the overlap of the two modes
- **Poisson click statistics**: legitimate vs accidental coincidences, giving success probability η and fidelity F = P_S·F_ic + (1 − P_S)/4

[`docs/model.md`](docs/model.md) lists every equation next to the function that implements it.

## Verification

- **Same results as the original scripts.** `python/tests/legacy_reference.py` is a
  line-for-line port of the original thesis scripts. The tests check that the refactored
  model agrees with it across altitudes, separations, day/night and both receivers
  (to < 10⁻⁴, limited by the original's numerical integration).
- **Thesis numbers.** Tables 4.1 and 4.2, the baseline operating point and the Appendix
  A/B values are all asserted in both the MATLAB and Python test suites.
- **Physics checks.** Wider gates raise η and lower F, timing error degrades matched-filter fidelity, 
  the arrival-time estimator recovers known offsets.
- **Continuous integration.** GitHub Actions runs both suites on every push
  (`.github/workflows/tests.yml`).

## What changed from the original thesis code

The thesis was developed across about 30 exploratory scripts, each of which had its own
copy of the ~400-line model. This repository condenses the three scripts listed in the
thesis appendices (baseline, adaptive gating V6, matched filtering V8) into one package:

- **one model**: every equation lives in exactly one function, so baseline, adaptive
  gating and matched filtering share the same code
- **closed-form gate integrals**: the trapezoid-rule integrals for P_gw and γ are replaced by exact `erf` expressions
- **no globals or 30-argument calls**: parameters are a single struct/dataclass with named fields and presets
- **no toolbox dependencies**: the Statistics Toolbox `poissrnd` is replaced by a small built-in sampler
- **reproducible randomness**: the controller takes a seed

## Citation

```bibtex
@thesis{wind2025uplink,
  author = {Nicholas Wind},
  title  = {Noise Mitigation Strategies for Satellite Quantum Uplinks},
  school = {UNSW Sydney, School of Electrical Engineering and Telecommunications},
  type   = {Bachelor of Engineering (Honours) thesis},
  year   = {2025}
}
```

The baseline uplink model follows S. Srikara et al.'s discrete-variable uplink framework
(see the thesis bibliography for full references).

## License

MIT. See [LICENSE](LICENSE).
