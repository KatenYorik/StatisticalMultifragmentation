#ifndef MULTIFRAGMENTATION_PARAMETERS_H
#define MULTIFRAGMENTATION_PARAMETERS_H

#include <CLHEP/Units/PhysicalConstants.h>

#include <memory>
#include <vector>

#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {

  class VLevelDensity {
  public:
    virtual ~VLevelDensity() = default;

    virtual MultifragmentationFloat GetInvLevelDensity(AtomicMass atomicMass) const = 0;

    virtual MultifragmentationStr GetName() const = 0;

    virtual bool IsColdFragmentation() const { return false; }
  };

  using LevelDensityPtr = std::shared_ptr<const VLevelDensity>;

  class ArticleLevelDensity : public VLevelDensity {
  public:
    explicit ArticleLevelDensity(MultifragmentationFloat epsilon0);

    MultifragmentationFloat GetInvLevelDensity(AtomicMass atomicMass) const override;

    MultifragmentationStr GetName() const override;

  private:
    MultifragmentationFloat epsilon0_;
  };

  class FortranLevelDensity : public VLevelDensity {
  public:
    explicit FortranLevelDensity(MultifragmentationFloat epsilon0);

    MultifragmentationFloat GetInvLevelDensity(AtomicMass atomicMass) const override;

    MultifragmentationStr GetName() const override;

  private:
    MultifragmentationFloat epsilon0_;
  };

  class SurfaceCorrectedLevelDensity : public VLevelDensity {
  public:
    SurfaceCorrectedLevelDensity(MultifragmentationFloat epsilon0,
                                 MultifragmentationFloat surfaceCoefficient);

    MultifragmentationFloat GetInvLevelDensity(AtomicMass atomicMass) const override;

    MultifragmentationStr GetName() const override;

  private:
    MultifragmentationFloat epsilon0_;
    MultifragmentationFloat surfaceCoefficient_;
  };

  class NoInternalExcitation : public VLevelDensity {
  public:
    MultifragmentationFloat GetInvLevelDensity(AtomicMass atomicMass) const override;

    MultifragmentationStr GetName() const override;

    bool IsColdFragmentation() const override;
  };

  enum class SurfaceScheme {
    Exact,
    LowTemperature,
  };

  enum class MassScheme {
    Table,
    Droplet,
  };

  enum class TranslationalEntropyScheme {
    Clipped,
    Unclipped,
    Smooth,
  };

  struct ParametersConfig {
    MultifragmentationFloat bindingEnergy = 16.0 * CLHEP::MeV;

    MultifragmentationFloat epsilon0 = 16.0 * CLHEP::MeV;

    MultifragmentationFloat surfaceLevelDensityCoefficient = 3.13;

    LevelDensityPtr levelDensity = nullptr;

    AtomicMass maxCachedA = AtomicMass(300);

    MultifragmentationFloat beta0 = 18.0 * CLHEP::MeV;

    MultifragmentationFloat criticalTemp = 18.0 * CLHEP::MeV;

    MultifragmentationFloat gamma0 = 25.0 * CLHEP::MeV;

    MultifragmentationFloat radius0 = 1.17 * CLHEP::fermi;

    MultifragmentationFloat gapWidth = 1.4 * CLHEP::fermi;

    MultifragmentationFloat kappa = 1.0;

    MultifragmentationFloat kappaCoulomb = 2.0;

    MultifragmentationFloat maxMeanMultiplicityLight = 3.3;

    MultifragmentationFloat maxMeanMultiplicityHeavy = 2.6;

    MultifragmentationFloat mixingThreshold = 0.55;

    MultifragmentationFloat mixingSlope = 4.0;

    SurfaceScheme surfaceScheme = SurfaceScheme::Exact;

    MassScheme massScheme = MassScheme::Table;

    TranslationalEntropyScheme translationalEntropyScheme = TranslationalEntropyScheme::Clipped;
  };

  class Parameters {
  public:
    explicit Parameters(const ParametersConfig& config = ParametersConfig());

    const ParametersConfig& GetConfig() const;

    MultifragmentationStr GetLabel() const;

    MultifragmentationFloat GetE0() const;

    MultifragmentationFloat GetEpsilon0() const;

    MultifragmentationFloat GetBeta0() const;

    MultifragmentationFloat GetCriticalTemp() const;

    bool IsColdFragmentation() const;

    MultifragmentationFloat GetGamma0() const;

    MultifragmentationFloat Getr0() const;

    MultifragmentationFloat GetGapWidth() const;

    MultifragmentationFloat GetKappa() const;

    MultifragmentationFloat GetKappaCoulomb() const;

    MultifragmentationFloat GetCoulomb() const;

    MultifragmentationFloat GetCoulombChannel() const;

    MultifragmentationFloat GetMaxMeanMultiplicity(AtomicMass atomicMass) const;

    MultifragmentationFloat GetMixingThreshold() const;

    MultifragmentationFloat GetMixingSlope() const;

    SurfaceScheme GetSurfaceScheme() const;

    MassScheme GetMassScheme() const;

    TranslationalEntropyScheme GetTranslationalEntropyScheme() const;

    MultifragmentationFloat LimitTranslationalEntropy(MultifragmentationFloat entropy) const;

    MultifragmentationFloat GetInvLevelDensity(AtomicMass atomicMass) const;

    MultifragmentationFloat GetFreeVolumeFactor(AtomicMass atomicMass,
                                                MultifragmentationUInt multiplicity) const;

    MultifragmentationFloat GetFreeVolume(AtomicMass atomicMass,
                                          MultifragmentationUInt multiplicity) const;

  private:
    ParametersConfig config_;
    LevelDensityPtr levelDensity_;
    std::vector<MultifragmentationFloat> invLevelDensityTable_;
    MultifragmentationFloat coulomb_ = 0;
    MultifragmentationFloat coulombChannel_ = 0;
    bool coldFragmentation_ = false;
  };

  extern Parameters parameters;

  namespace presets {
    Parameters Article();

    Parameters FortranReference();

    Parameters BotvinaFig5();

    Parameters ColdFragmentation();
  }

}

#endif
