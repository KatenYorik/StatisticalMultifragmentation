# Changelog

## Unreleased — 2026-12-12

* **The default `ε(A)` form now matches the `newsmm_k.for` reference implementation** (`FortranLevelDensity`,
  `ε₀/(1 + 0.002·(A/25)²)`), replacing the form used in the papers, `ε₀(1 + 3/(A − 1))`: `Parameters` with an empty
  `ParametersConfig::levelDensity` and the global `smm::parameters` now use it.  The rationale is the comparison with
  ALADIN: charge asymmetries on the evaporation side (Schüttauf et al., NPA 607 (1996) 457; Au + Cu from Bondorf et
  al., Phys. Rep. 257 (1995), Fig. 7.13) follow the reference form; fitting the coefficient of `(A/25)²` gives
  0.0014–0.0020 (using both the reference implementation's decay and Geant4 AN de-excitation); the paper form and a
  constant `ε₀` are ruled out; and the caloric curve is closer to ALADIN (+0.38 / +0.23 MeV, compared with +0.69 /
  +1.21 for the paper form).
* `presets::Article()` and `presets::BotvinaFig5()` now set `ArticleLevelDensity` explicitly — their physics is
  unchanged.
* After using the cold-fragmentation parameter set, the `breakup` test restores the default parameter set
  (`Parameters()`) rather than `presets::Article()`.
* With the same seed, output using the default parameter set changes; output with explicit `presets::` parameter sets
  does not.

## 1.0.0 — 2026-12-10

First public release.  Compared with the last working snapshot (2026-11-30), neither the physics nor the sequence of
random draws changed: with the same seed, `breakup_decay` produces byte-for-byte identical output.

* Source files reorganized by role: `model/`, `channel/`, `sampler/`, `decay/`, `util/`; headers are included relative
  to the package root (`#include "StatisticalMultifragmentation/channel/Channel.h"`).
* The RJMCMC sampler (`PartitionWeight`, `PartitionChain`, `MicrocanonicalRJMCMC`) was moved from the `smm::draft`
  namespace to `smm`.
* CMake: builds against a user-installed Geant4 (`find_package(Geant4 11.3)`; no Geant4 files are included in the
  repository or downloaded during the build), the `smm::StatisticalMultifragmentation` target, installation with the
  `StatisticalMultifragmentationConfig.cmake` package, and the options `SMM_GEANT4_DECAY` (default: whether Geant4
  provides `G4FermiBreakUpAN`), `SMM_BUILD_EXAMPLES`, `SMM_BUILD_TESTS`, and `SMM_WERROR`.  The previous
  `CMakeLists.txt` and `Config.cmake.in` had been taken from another project and did not configure successfully.
* Examples: `breakup_decay`, `caloric_curve` with `plot_caloric.py`, and a digitization of the ALADIN data.
* ctest tests: `breakup`, `temperature`, `chain_balance`, `decay`.
* Tested with Geant4 11.5.0 (full installation, default multithreaded build): building with `-Werror`, tests,
  installation and building the examples against the installed package, and both static and shared library builds.
  The output of breakup without de-excitation is byte-for-byte identical on 11.5.0 and 11.4.3.  With Geant4 11.3.2
  (without `G4FermiBreakUpAN`), the library builds without `smm::Geant4Decay`.

## Before 1.0.0 — development without version control

The module was rewritten from scratch instead of patching `G4StatMF` (`de_excitation/multifragmentation` in Geant4)
following an audit of the latter.

* **October 2026, before October 24** — `Parameters` (constants and material functions, `presets::` parameter sets),
  `Temperature` (channel temperature functions, evaluated once per temperature), `Fragment`, and `Channel` (channel
  energy balance).
* **October 24** — channel temperature found using a safeguarded Newton method instead of bisection: across 11,696
  channels, the same root to within 10⁻¹², with 6.1 `E*(T)` evaluations versus 48; root selection in the `Stable`,
  `ThreeRoots`, and `AboveCritical` regimes, with warnings.
* **October 24–25** — RJMCMC sampler over (A, Z) partitions; cross-checked against exhaustive enumeration with a cap
  on the number of fragments.
* **October 27** — `Channel` supports composition changes (`AddFragment` and `RemoveFragment` in O(1)); partition
  entropy in the channel; fragment sums as channel fields; the chain modifies one channel in place and rolls back
  rejected moves.  Schemes for handling translational entropy below zero (`Clipped`, `Unclipped`, `Smooth`).
* **November 4** — the channel stores pointers to cached fragments instead of copies; split/merge moves involving 2–4
  parts and a hypergeometric distribution for a piece's charge are `ChainConfig` options; the previous moves remain
  the default.
* **November 5** — `StatisticalMultifragmentation::BreakItUp` using an RJMCMC chain (microcanonical ensemble).
* **November 7** — logarithms via `G4Log` and `G4Pow`; chain trajectories unchanged.
* **November 8** — **fixed**: nuclide selection queried the AME12 mass table, so for sources far from the valley of
  stability the chain had no way to start, and `BreakItUp` returned the whole nucleus.  It now uses the original SMM
  rule: `A = 1` or `0 < Z < A`; `G4Exception` warnings are issued for nuclei outside AME12 and unbound fragments in
  the products.  `ratio^(1/4)` in `Temperature` is computed with `sqrt(sqrt)` instead of `std::pow`.
* **November 10** — fast path for two-part chain moves; trajectories unchanged.
* **November 28** — `Geant4Decay`: secondary decay of products by `G4ExcitationHandler` with the AN Fermi model.
* **November 30** — working snapshot for release: the module core and `Geant4Decay`.
