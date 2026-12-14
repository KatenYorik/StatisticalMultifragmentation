# StatisticalMultifragmentation

A C++17 Statistical Multifragmentation Model (SMM) library: the breakup of a hot nucleus in the
microcanonical ensemble.  Partitions in (A, Z) are sampled by an RJMCMC chain with no upper limit on the number of
fragments, and the channel temperature is found using Newton's method.  The result of the breakup is **excited primary
fragments**, as with `G4VMultiFragmentation::BreakItUp`.  Their secondary decay is handled by Geant4 itself
(`G4ExcitationHandler`); for calculations without a full Geant4 application, the `smm::Geant4Decay` adapter is
provided, in which light nuclei are broken up using the AN Fermi model (`G4FermiBreakUpAN`).

![Caloric curve for gold](docs/caloric_curve.png)

## Project layout

```
StatisticalMultifragmentation/
  StatisticalMultifragmentation.{h,cpp}   top-level object: BreakItUp(const Particle&) -> ParticleVector
  model/     Parameters, Temperature, Fragment
             model parameters (presets:: sets), temperature functions, fragment (A, Z)
  channel/   Channel, ChannelTemperatureSolver
             breakup channel: composition, energy balance E*(T), temperature, entropy, product kinematics
  sampler/   PartitionWeight, PartitionChain, MicrocanonicalRJMCMC
             partition weight and fragment cache, RJMCMC chain over (A, Z) partitions, microcanonical ensemble
  decay/     Geant4Decay
             secondary decay of products via G4ExcitationHandler (Fermi AN)
  util/      DataTypes, Particle
examples/
  breakup_decay/    nuclear breakup and product decay, event summary
  caloric_curve/    caloric curve: program, plot_caloric.py plotting script, ALADIN data
tests/              tests run with ctest
cmake/              StatisticalMultifragmentationConfig.cmake template
```

## Dependencies

* A C++17 compiler, CMake 3.16 or newer;
* Geant4 11.3 or newer installed (with its CLHEP).  Geant4 is neither included in the repository nor downloaded during
  the build: CMake locates the user's installation via `find_package(Geant4)`.  The `smm::Geant4Decay` adapter is built
  only if this installation provides `G4FermiBreakUpAN` (Geant4 11.4 and newer); with Geant4 11.3, the library is built
  without it — breakup works, and the Geant4 application itself performs the product decay;
* The Geant4 ENSDFSTATE and PhotonEvaporation datasets — for nuclear tables and for `smm::Geant4Decay`, respectively.
  Geant4 looks for them in its data directory (`GEANT4_DATA_DIR`, which is set by `geant4.sh`); if the datasets are
  stored elsewhere, their paths are set with `G4ENSDFSTATEDATA` and `G4LEVELGAMMADATA`.  No other datasets are needed.

Tested with Geant4 11.5.0 and 11.3.2 (g++ 13.3, CMake 3.28, Ubuntu 24.04).

## Building, testing, and installation

```shell
source <geant4>/bin/geant4.sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
cd build && ctest --output-on-failure && cd ..
cmake --install build --prefix <prefix>
```

Without `geant4.sh`, the path to the Geant4 installation is passed explicitly: `-DGeant4_DIR=<geant4>/lib/cmake/Geant4`
or `-DCMAKE_PREFIX_PATH=<geant4>`.  CMake prints the detected version and the adapter decision as
`StatisticalMultifragmentation: Geant4 <version> from <path>; smm::Geant4Decay: ON|OFF`.

| Option | Default | Description |
|---|---|---|
| `SMM_GEANT4_DECAY` | `ON` if Geant4 provides `G4FermiBreakUpAN` | Build `smm::Geant4Decay`, the `breakup_decay` example, and the `decay` test |
| `SMM_BUILD_EXAMPLES` | `ON` (when this is the top-level project) | Build `examples/` |
| `SMM_BUILD_TESTS` | `ON` (when this is the top-level project) | Build `tests/` and register them with ctest |
| `SMM_WERROR` | `OFF` | Enable `-Werror` for the library, examples, and tests |

The installed files are the library, headers in `<prefix>/include/StatisticalMultifragmentation/`, and a CMake package
in `<prefix>/lib/cmake/StatisticalMultifragmentation/`.  When consumed, the package requires a Geant4 version at least
as recent as the one it was built against (`find_dependency(Geant4 <major>.<minor>)`; using the same installation is
recommended) and reports whether the adapter is available: via the `StatisticalMultifragmentation_GEANT4_DECAY`
variable and the `SMM_WITH_GEANT4_DECAY` macro in code.

## Usage

In your project:

```cmake
find_package(StatisticalMultifragmentation 1.0 REQUIRED)
target_link_libraries(app PRIVATE smm::StatisticalMultifragmentation)
```

Include headers relative to the package root:

```cpp
#include "G4NucleiProperties.hh"

#include "StatisticalMultifragmentation/StatisticalMultifragmentation.h"
#include "StatisticalMultifragmentation/decay/Geant4Decay.h"

smm::Geant4Decay::PrepareParticles();
smm::StatisticalMultifragmentation model;
smm::Geant4Decay decay;

const double mass = G4NucleiProperties::GetNuclearMass(197, 79) + 5. * 197;   // E*/A = 5 MeV
const smm::Particle nucleus(smm::AtomicMass(197u), smm::ChargeNumber(79u), smm::LorentzVector(0., 0., 0., mass));
const smm::ParticleVector primaries = model.BreakItUp(nucleus);
const smm::ParticleVector products = decay.Decay(primaries);
```

* Model parameters are held in the global `smm::parameters`; the default is `smm::Parameters()`: the `ε(A)` form of the
  Fortran reference implementation (`FortranLevelDensity`, `ε₀/(1 + 0.002·(A/25)²)`, `ε₀ = 16` MeV), with all other
  parameters as in the papers (Bondorf et al., Phys. Rep. 257 (1995)).  `smm::presets::Article()` uses all parameters
  from the papers, including `ε₀(1 + 3/(A − 1))`.  Select the parameter set before the first fragment is created:
  fragments cache tabulated quantities when constructed.
* `BreakItUp` keeps its chain between events: use one object per thread.  The chain is configured with
  `smm::RJMCMCConfig` (burn-in and thinning per nucleon; moves are configured with `smm::ChainConfig`).
* Geant4 particles should preferably be defined before the first model call (`Geant4Decay::PrepareParticles()` or a
  physics list): `G4NucleiProperties` takes the masses of n, p, d, t, ³He, and α from the particle table if they are
  defined, and otherwise from AME12 (for d, the difference is 0.2 keV).  This is mandatory for `smm::Geant4Decay`.
* The default Fermi model in Geant4 11.4 is VI, and from Geant4 11.5 onward it is AN; `Geant4Decay` explicitly selects
  AN in either version and verifies that both the handler and `G4Evaporation` use it.  A multithreaded program using AN
  requires Geant4 11.5, which fixes the thread safety of `G4FermiBreakUpAN` (11.5 release notes).  To use the VI model,
  set `Geant4DecayConfig::fermiModel = Geant4FermiModel::VI`.
* γ rays and conversion electrons are not added to `ParticleVector`: their combined four-momentum is available from
  `Geant4Decay::GetRadiated()`.

## Examples

They are built together with the library (`build/examples/`) or separately against an installed package:
`cmake -S examples -B build-examples -DCMAKE_PREFIX_PATH=<prefix>`.

### `breakup_decay`

Built together with `smm::Geant4Decay` (`SMM_GEANT4_DECAY=ON`).

```
breakup_decay [A0 Z0 E*/A events seed]      defaults: 197 79 5 1000 12345
```

Prints the breakup temperature, multiplicities before and after decay, `Z_bound`, light-nucleus yields, the A, Z, and
energy balance, and the breakup and decay times per event.

### `caloric_curve`

```
caloric_curve [--A0 197] [--Z0 79] [--emin 1] [--emax 16] [--estep 1] [--events 2000] [--seed 12345]
              [--preset article|fortran|fortran_eps|botvina5] [--decay] [--out caloric.csv]
python3 examples/caloric_curve/plot_caloric.py [label=]caloric.csv ... [--heli] [-o caloric_curve.png]
```

For each source E*/A, the program reports the mean partition temperature, multiplicity, primary-fragment `Z_max` and
`Z_bound`, and the isotope temperature `T_HeLi = 16/ln(2.18 R)`,
`R = (Y(⁶Li)/Y(⁷Li)) / (Y(³He)/Y(⁴He))`.  With `--decay`, `T_HeLi` is calculated from the Geant4 de-excitation
products (only when `SMM_GEANT4_DECAY=ON`); without it, the primary fragments are used.
`plot_caloric.py` plots up to three curves against the ALADIN data (Pochodzalla et al., PRL 75 (1995) 1040; digitization
of Figure 2 — `examples/caloric_curve/data/`); `--heli` adds the model `T_HeLi`.  The figure at the top shows `article`
and `fortran_eps`, 2000 events per point, Geant4 11.5.0; with `--decay`, calculating one parameter set takes about a
minute.

After de-excitation, `T_HeLi` rises sharply at high E*/A (for `article`, between 13 and 14 MeV/nucleon; for
`fortran_eps`, between 15 and 16).  This is a model threshold, not noise: primary α particles carry internal excitation
energy `U = 4T²/ε`, and when it crosses the ⁴He → t + p breakup threshold (19.8 MeV, T ≈ 9 MeV), Geant4 breaks up
almost all primary α particles — the output contains less ⁴He and more ³He.

## Tests

| Test | What it checks |
|---|---|
| `breakup` | Conservation of A, Z, and four-momentum in `BreakItUp` (source at rest and in motion); product excitation equals the fragment's `U(T)`; sources that do not break up; retry after kinematic rejection; nuclide selection rule |
| `temperature` | Root of `E*(T) = E*` and the channel derivative `dE*/dT` at chain states; agreement with the chain temperature |
| `chain_balance` | Chain frequencies compared with the exact distribution from exhaustive enumeration of (A, Z) partitions of small nuclei — detailed balance for different moves |
| `decay` | `Geant4Decay` (when `SMM_GEANT4_DECAY=ON`): conservation of A, Z, energy, and momentum including γ rays; no unbound light nuclei in the output |

## History

[`CHANGELOG.md`](CHANGELOG.md).
