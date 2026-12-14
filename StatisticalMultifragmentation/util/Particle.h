#ifndef MULTIFRAGMENTATION_PARTICLE_H
#define MULTIFRAGMENTATION_PARTICLE_H

#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {
  class Particle {
  public:
    Particle() = delete;

    Particle(const Particle&) = default;
    Particle(Particle&&) = default;

    Particle& operator=(const Particle&) = default;
    Particle& operator=(Particle&&) = default;

    Particle(AtomicMass atomicMass, ChargeNumber chargeNumber, const LorentzVector& momentum);

    NucleiData GetNucleiData() const;

    AtomicMass GetAtomicMass() const;

    ChargeNumber GetChargeNumber() const;

    const LorentzVector& GetMomentum() const;

    MultifragmentationFloat GetExcitationEnergy() const;

    MultifragmentationFloat GetGroundStateMass() const;

    bool IsStable() const;

  private:
    void CalculateMassAndExcitationEnergy();

    AtomicMass atomicMass_;
    ChargeNumber chargeNumber_;
    LorentzVector momentum_;

    MultifragmentationFloat groundStateMass_ = 0;
    MultifragmentationFloat excitationEnergy_ = 0;
  };
}

#endif
