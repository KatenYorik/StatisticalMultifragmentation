#ifndef MULTIFRAGMENTATION_CHANNEL_H
#define MULTIFRAGMENTATION_CHANNEL_H

#include <vector>

#include "StatisticalMultifragmentation/model/Fragment.h"
#include "StatisticalMultifragmentation/model/Temperature.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"
#include "StatisticalMultifragmentation/util/Particle.h"

namespace smm {

  using ParticleVector = std::vector<Particle>;

  enum class ChannelStatus {
    Ok,
    ExcludedLightFragment,
    UnknownNuclide,
    InfeasibleGeometry,
    PlacementFailed,
    NoKineticEnergy,
    ChannelClosed,
    TemperatureNotFound,
  };

  enum class TemperatureRegion {
    Stable,
    ThreeRoots,
    AboveCritical,
  };

  struct ChannelTemperature {
    ChannelStatus status = ChannelStatus::Ok;

    TemperatureRegion region = TemperatureRegion::Stable;

    MultifragmentationFloat value = 0.;

    MultifragmentationUInt evaluations = 0;
  };

  struct ChannelDiagnostics {
    MultifragmentationUInt layoutRestarts = 0;

    MultifragmentationFloat initialPotential = 0.;

    MultifragmentationFloat finalPotential = 0.;

    MultifragmentationFloat coulombScale = 0.;

    MultifragmentationFloat energyScale = 1.;
  };

  class Channel {
  public:
    Channel() = delete;

    Channel(AtomicMass atomicMass, ChargeNumber chargeNumber);

    Channel(AtomicMass atomicMass, ChargeNumber chargeNumber, const std::vector<const Fragment*>& fragments);

    Channel(AtomicMass atomicMass, ChargeNumber chargeNumber, const FragmentVector& fragments);

    Channel(AtomicMass atomicMass, ChargeNumber chargeNumber, FragmentVector&& fragments) = delete;

    Channel(const Channel&) = default;

    Channel(Channel&&) = default;

    Channel& operator=(const Channel&) = default;

    Channel& operator=(Channel&&) = default;

    ~Channel() = default;

    void AddFragment(const Fragment& fragment);

    void RemoveFragment(MultifragmentationUInt index);

    const std::vector<const Fragment*>& GetFragments() const;

    const Fragment& GetFragment(MultifragmentationUInt index) const { return *fragments_[index]; }

    MultifragmentationUInt GetMultiplicity() const { return MultifragmentationUInt(fragments_.size()); }

    MultifragmentationUInt GetFragmentCount(AtomicMass atomicMass, ChargeNumber chargeNumber) const;

    ChannelStatus CheckFragments() const;

    MultifragmentationFloat GetCoulombEnergy() const;

    MultifragmentationFloat GetTranslationalEnergy(const Temperature& temperature) const;

    MultifragmentationFloat GetTranslationalHeatCapacity() const {
      return 1.5 * MultifragmentationFloat(GetMultiplicity() - 1);
    }

    MultifragmentationFloat GetEnergy(const Temperature& temperature) const {
      return constant_ + bulk_ * temperature.GetValueSqr() + surface_ * temperature.GetSurfaceEnergyPerA23()
             - surfaceZero_ + GetTranslationalHeatCapacity() * temperature.GetValue();
    }

    MultifragmentationFloat GetHeatCapacity(const Temperature& temperature) const {
      return 2. * bulk_ * temperature.GetValue() + surface_ * temperature.GetSurfaceHeatCapacityPerA23()
             + GetTranslationalHeatCapacity();
    }

    ChannelTemperature FindTemperature(MultifragmentationFloat excitationEnergy,
                                       MultifragmentationFloat initialGuess) const;

    MultifragmentationFloat GetEntropy(const Temperature& temperature) const;

    MultifragmentationFloat GetTranslationalEntropy(const Temperature& temperature) const;

    ChannelStatus GetParticles(const Temperature& temperature, ParticleVector& products);

    const std::vector<Vector3>& GetPositions() const;

    const ChannelDiagnostics& GetDiagnostics() const;

    void SetCoulombPropagation(bool enabled);

  private:
    MultifragmentationUInt CountIndex(AtomicMass atomicMass, ChargeNumber chargeNumber) const;

    bool FitsSource(AtomicMass atomicMass, ChargeNumber chargeNumber) const;

    void RequireComplete(const char* method) const;

    ChannelStatus PrepareLayout();

    ChannelStatus PlaceFragments();

    void SampleThermalVelocities(const Temperature& temperature);

    void PropagateCoulomb();

    void ScaleCoulombImpulse();

    bool ScaleToEnergy(MultifragmentationFloat kineticEnergy);

    MultifragmentationFloat CoulombPotential(const std::vector<Vector3>& positions) const;

    void CoulombAccelerations(const std::vector<Vector3>& positions,
                              std::vector<Vector3>& accelerations) const;

    Fragment nucleus_;

    std::vector<const Fragment*> fragments_;

    MultifragmentationFloat constant_ = 0.;

    MultifragmentationFloat bulk_ = 0.;

    MultifragmentationFloat surface_ = 0.;

    MultifragmentationFloat surfaceZero_ = 0.;

    MultifragmentationFloat coulombEnergy_ = 0.;

    MultifragmentationUInt sumA_ = 0;
    MultifragmentationUInt sumZ_ = 0;

    MultifragmentationFloat logMass_ = 0.;
    MultifragmentationFloat logDegeneracy_ = 0.;
    MultifragmentationFloat logFactorials_ = 0.;

    std::vector<MultifragmentationUInt> fragmentCounts_;

    MultifragmentationUInt excludedFragments_ = 0;
    MultifragmentationUInt unknownNuclides_ = 0;

    std::vector<MultifragmentationFloat> logInteger_;

    std::vector<MultifragmentationFloat> logFreeVolume_;

    MultifragmentationFloat logSourceMass_ = 0.;

    std::vector<MultifragmentationUInt> charged_;

    std::vector<MultifragmentationFloat> radii_;

    MultifragmentationFloat placementRadius_ = 0.;
    bool coulombPropagation_ = true;

    std::vector<MultifragmentationFloat> masses_;
    std::vector<Vector3> positions_;
    std::vector<Vector3> thermalVelocities_;
    std::vector<Vector3> velocities_;
    std::vector<Vector3> accelerations_;
    ChannelDiagnostics diagnostics_;
  };

}

#endif
