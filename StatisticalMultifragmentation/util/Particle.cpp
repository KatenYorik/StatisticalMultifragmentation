#include <iomanip>
#include <CLHEP/Units/PhysicalConstants.h>

#include "StatisticalMultifragmentation/util/Particle.h"
#include "G4NucleiProperties.hh"

using namespace smm;

Particle::Particle(AtomicMass atomicMass, ChargeNumber chargeNumber, const LorentzVector& momentum)
  : atomicMass_(atomicMass)
  , chargeNumber_(chargeNumber)
  , momentum_(momentum)
{
  CalculateMassAndExcitationEnergy();
}

NucleiData Particle::GetNucleiData() const {
  return {
    atomicMass_,
    chargeNumber_,
  };
}

AtomicMass Particle::GetAtomicMass() const {
  return atomicMass_;
}

ChargeNumber Particle::GetChargeNumber() const {
  return chargeNumber_;
}

const LorentzVector& Particle::GetMomentum() const {
  return momentum_;
}

MultifragmentationFloat Particle::GetExcitationEnergy() const {
  return excitationEnergy_;
}

MultifragmentationFloat Particle::GetGroundStateMass() const {
  return groundStateMass_;
}

bool Particle::IsStable() const {
  return excitationEnergy_ <= 0.;
}

void Particle::CalculateMassAndExcitationEnergy() {
  groundStateMass_ = G4NucleiProperties::GetNuclearMass(MultifragmentationInt(atomicMass_), MultifragmentationInt(chargeNumber_));
  excitationEnergy_ = momentum_.mag() - groundStateMass_;
  if (excitationEnergy_ < 0.) {
    excitationEnergy_ = 0.;
  }
}
