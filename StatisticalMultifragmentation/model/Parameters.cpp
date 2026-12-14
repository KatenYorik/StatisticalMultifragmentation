#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "StatisticalMultifragmentation/model/Parameters.h"

using namespace smm;

namespace {
  const MultifragmentationFloat kInfinity = std::numeric_limits<MultifragmentationFloat>::infinity();

  void Require(bool condition, const MultifragmentationStr& message) {
    if (!condition) {
      throw std::invalid_argument("smm::Parameters: " + message);
    }
  }

  void Validate(const ParametersConfig& config) {
    Require(config.bindingEnergy > 0., "W0 must be positive");
    Require(config.epsilon0 > 0., "epsilon0 must be positive (use NoInternalExcitation to switch "
                                  "internal degrees of freedom off)");
    Require(config.beta0 >= 0., "beta0 must be non-negative");
    Require(config.criticalTemp > 0. && std::isfinite(config.criticalTemp),
            "critical temperature must be positive and finite (use NoInternalExcitation for "
            "cold fragmentation)");
    Require(config.gamma0 >= 0., "gamma0 must be non-negative");
    Require(config.radius0 > 0., "r0 must be positive");
    Require(config.gapWidth >= 0., "gap width must be non-negative");
    Require(config.kappa >= 0., "kappa must be non-negative");
    Require(config.kappaCoulomb > -1., "kappa_C must be greater than -1");
    Require(config.surfaceLevelDensityCoefficient >= 0.,
            "surface level density coefficient must be non-negative");
    Require(config.maxCachedA >= AtomicMass(4), "the eps(A) table must cover at least A = 4");
  }

  MultifragmentationFloat CoulombScale(const ParametersConfig& config) {
    return 0.6 * CLHEP::elm_coupling / config.radius0;
  }

  MultifragmentationFloat WignerSeitzFactor(const ParametersConfig& config) {
    return 1. / std::cbrt(1. + config.kappaCoulomb);
  }
}

ArticleLevelDensity::ArticleLevelDensity(MultifragmentationFloat epsilon0) : epsilon0_(epsilon0) {}

MultifragmentationFloat ArticleLevelDensity::GetInvLevelDensity(AtomicMass atomicMass) const {
  const MultifragmentationFloat mass = MultifragmentationFloat(atomicMass);
  if (mass <= 1.) {
    return 0.;
  }
  if (mass <= 4.) {
    return epsilon0_;
  }
  return epsilon0_ * (1. + 3. / (mass - 1.));
}

MultifragmentationStr ArticleLevelDensity::GetName() const {
  return "article";
}

FortranLevelDensity::FortranLevelDensity(MultifragmentationFloat epsilon0) : epsilon0_(epsilon0) {}

MultifragmentationFloat FortranLevelDensity::GetInvLevelDensity(AtomicMass atomicMass) const {
  const MultifragmentationFloat mass = MultifragmentationFloat(atomicMass);
  if (mass <= 1.) {
    return 0.;
  }
  const MultifragmentationFloat scaled = mass / 25.;
  return epsilon0_ / (1. + 0.0020 * scaled * scaled);
}

MultifragmentationStr FortranLevelDensity::GetName() const {
  return "fortran";
}

SurfaceCorrectedLevelDensity::SurfaceCorrectedLevelDensity(
  MultifragmentationFloat epsilon0, MultifragmentationFloat surfaceCoefficient)
  : epsilon0_(epsilon0)
  , surfaceCoefficient_(surfaceCoefficient)
{}

MultifragmentationFloat SurfaceCorrectedLevelDensity::GetInvLevelDensity(
  AtomicMass atomicMass) const {
  const MultifragmentationFloat mass = MultifragmentationFloat(atomicMass);
  if (mass <= 1.) {
    return 0.;
  }
  if (mass <= 4.) {
    return epsilon0_;
  }
  return epsilon0_ / (1. + surfaceCoefficient_ / std::cbrt(mass));
}

MultifragmentationStr SurfaceCorrectedLevelDensity::GetName() const {
  return "surface";
}

MultifragmentationFloat NoInternalExcitation::GetInvLevelDensity(AtomicMass atomicMass) const {
  return MultifragmentationFloat(atomicMass) <= 1. ? 0. : kInfinity;
}

MultifragmentationStr NoInternalExcitation::GetName() const {
  return "infinite";
}

bool NoInternalExcitation::IsColdFragmentation() const {
  return true;
}

Parameters::Parameters(const ParametersConfig& config)
  : config_(config)
  , levelDensity_(config.levelDensity)
  , invLevelDensityTable_(MultifragmentationUInt(config.maxCachedA) + 1, 0.)
{
  Validate(config_);

  if (levelDensity_ == nullptr) {
    levelDensity_ = std::make_shared<const FortranLevelDensity>(config_.epsilon0);
  }

  for (MultifragmentationUInt mass = 1; mass < invLevelDensityTable_.size(); ++mass) {
    invLevelDensityTable_[mass] = levelDensity_->GetInvLevelDensity(AtomicMass(mass));
  }
  coldFragmentation_ = levelDensity_->IsColdFragmentation();

  const MultifragmentationFloat scale = CoulombScale(config_);
  const MultifragmentationFloat wignerSeitz = WignerSeitzFactor(config_);
  coulomb_ = scale * (1. - wignerSeitz);
  coulombChannel_ = scale * wignerSeitz;

  Require(std::abs(coulomb_ + coulombChannel_ - scale) < 1.0e-9 * scale,
          "internal error: Coulomb coefficients do not add up");
}

const ParametersConfig& Parameters::GetConfig() const {
  return config_;
}

MultifragmentationStr Parameters::GetLabel() const {
  std::ostringstream out;
  out << "W0=" << config_.bindingEnergy / CLHEP::MeV << " eps0=" << config_.epsilon0 / CLHEP::MeV
      << " eps(A)=" << levelDensity_->GetName() << " beta0=" << config_.beta0 / CLHEP::MeV
      << " Tc=" << config_.criticalTemp / CLHEP::MeV << " gamma=" << config_.gamma0 / CLHEP::MeV
      << " r0=" << config_.radius0 / CLHEP::fermi << " d=" << config_.gapWidth / CLHEP::fermi
      << " kappa=" << config_.kappa << " kappaC=" << config_.kappaCoulomb
      << " surface=" << (config_.surfaceScheme == SurfaceScheme::Exact ? "exact" : "lowT")
      << " mass=" << (config_.massScheme == MassScheme::Table ? "table" : "droplet")
      << " Str=" << (config_.translationalEntropyScheme == TranslationalEntropyScheme::Clipped     ? "clip"
                     : config_.translationalEntropyScheme == TranslationalEntropyScheme::Unclipped ? "raw"
                                                                                                    : "smooth");
  return out.str();
}

MultifragmentationFloat Parameters::GetE0() const {
  return config_.bindingEnergy;
}

MultifragmentationFloat Parameters::GetEpsilon0() const {
  return config_.epsilon0;
}

MultifragmentationFloat Parameters::GetBeta0() const {
  return config_.beta0;
}

MultifragmentationFloat Parameters::GetCriticalTemp() const {
  return config_.criticalTemp;
}

bool Parameters::IsColdFragmentation() const {
  return coldFragmentation_;
}

MultifragmentationFloat Parameters::GetGamma0() const {
  return config_.gamma0;
}

MultifragmentationFloat Parameters::Getr0() const {
  return config_.radius0;
}

MultifragmentationFloat Parameters::GetGapWidth() const {
  return config_.gapWidth;
}

MultifragmentationFloat Parameters::GetKappa() const {
  return config_.kappa;
}

MultifragmentationFloat Parameters::GetKappaCoulomb() const {
  return config_.kappaCoulomb;
}

MultifragmentationFloat Parameters::GetCoulomb() const {
  return coulomb_;
}

MultifragmentationFloat Parameters::GetCoulombChannel() const {
  return coulombChannel_;
}

MultifragmentationFloat Parameters::GetMaxMeanMultiplicity(AtomicMass atomicMass) const {
  return atomicMass <= AtomicMass(110) ? config_.maxMeanMultiplicityLight
                                       : config_.maxMeanMultiplicityHeavy;
}

MultifragmentationFloat Parameters::GetMixingThreshold() const {
  return config_.mixingThreshold;
}

MultifragmentationFloat Parameters::GetMixingSlope() const {
  return config_.mixingSlope;
}

SurfaceScheme Parameters::GetSurfaceScheme() const {
  return config_.surfaceScheme;
}

MassScheme Parameters::GetMassScheme() const {
  return config_.massScheme;
}

TranslationalEntropyScheme Parameters::GetTranslationalEntropyScheme() const {
  return config_.translationalEntropyScheme;
}

MultifragmentationFloat Parameters::LimitTranslationalEntropy(MultifragmentationFloat entropy) const {
  switch (config_.translationalEntropyScheme) {
    case TranslationalEntropyScheme::Clipped:
      return std::max(entropy, 0.);
    case TranslationalEntropyScheme::Unclipped:
      return entropy;
    case TranslationalEntropyScheme::Smooth:
      return entropy > 0. ? entropy + std::log1p(std::exp(-entropy)) : std::log1p(std::exp(entropy));
  }
  return entropy;
}

MultifragmentationFloat Parameters::GetInvLevelDensity(AtomicMass atomicMass) const {
  const MultifragmentationUInt mass = MultifragmentationUInt(atomicMass);
  if (mass < invLevelDensityTable_.size()) {
    return invLevelDensityTable_[mass];
  }
  return levelDensity_->GetInvLevelDensity(atomicMass);
}

MultifragmentationFloat Parameters::GetFreeVolumeFactor(
  AtomicMass atomicMass, MultifragmentationUInt multiplicity) const {
  if (multiplicity <= 1) {
    return 0.;
  }
  const MultifragmentationFloat edge =
    1.
    + config_.gapWidth * (std::cbrt(MultifragmentationFloat(multiplicity)) - 1.)
        / (config_.radius0 * std::cbrt(MultifragmentationFloat(atomicMass)));
  return edge * edge * edge - 1.;
}

MultifragmentationFloat Parameters::GetFreeVolume(
  AtomicMass atomicMass, MultifragmentationUInt multiplicity) const {
  const MultifragmentationFloat r0 = config_.radius0;
  const MultifragmentationFloat normalVolume =
    4. / 3. * CLHEP::pi * r0 * r0 * r0 * MultifragmentationFloat(atomicMass);
  return GetFreeVolumeFactor(atomicMass, multiplicity) * normalVolume;
}

Parameters smm::parameters = Parameters(ParametersConfig());

Parameters presets::Article() {
  ParametersConfig config;
  config.levelDensity = std::make_shared<const ArticleLevelDensity>(config.epsilon0);
  return Parameters(config);
}

Parameters presets::FortranReference() {
  ParametersConfig config;
  config.levelDensity = std::make_shared<const FortranLevelDensity>(config.epsilon0);
  config.surfaceScheme = SurfaceScheme::LowTemperature;
  return Parameters(config);
}

Parameters presets::BotvinaFig5() {
  ParametersConfig config;
  config.levelDensity = std::make_shared<const ArticleLevelDensity>(config.epsilon0);
  config.kappaCoulomb = 5.;
  return Parameters(config);
}

Parameters presets::ColdFragmentation() {
  ParametersConfig config;
  config.levelDensity = std::make_shared<const NoInternalExcitation>();
  config.kappaCoulomb = 5.;
  return Parameters(config);
}
