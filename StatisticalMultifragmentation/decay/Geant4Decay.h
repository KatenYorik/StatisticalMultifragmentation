#ifndef MULTIFRAGMENTATION_DECAY_GEANT4DECAY_H
#define MULTIFRAGMENTATION_DECAY_GEANT4DECAY_H

#include <cstdint>
#include <memory>

#include "StatisticalMultifragmentation/channel/Channel.h"
#include "StatisticalMultifragmentation/util/DataTypes.h"
#include "StatisticalMultifragmentation/util/Particle.h"

class G4ExcitationHandler;

namespace smm {

  enum class Geant4FermiModel {
    AN,
    VI,
  };

  struct Geant4DecayConfig {
    Geant4FermiModel fermiModel = Geant4FermiModel::AN;
  };

  struct Geant4DecayTally {
    std::uint64_t fragments = 0;
    std::uint64_t handlerCalls = 0;
    std::uint64_t nuclei = 0;
    std::uint64_t excitedNuclei = 0;
    std::uint64_t gammas = 0;
    std::uint64_t electrons = 0;
    std::uint64_t others = 0;
    MultifragmentationFloat gammaEnergy = 0.;
    MultifragmentationFloat electronEnergy = 0.;
    MultifragmentationFloat residualExcitation = 0.;

    void Reset() { *this = Geant4DecayTally(); }
  };

  class Geant4Decay {
  public:
    explicit Geant4Decay(const Geant4DecayConfig& config = Geant4DecayConfig());

    ~Geant4Decay();

    Geant4Decay(const Geant4Decay&) = delete;
    Geant4Decay& operator=(const Geant4Decay&) = delete;

    static void PrepareParticles();

    ParticleVector Decay(const Particle& fragment);

    ParticleVector Decay(const ParticleVector& fragments);

    void DecayInto(const Particle& fragment, ParticleVector& products);

    const LorentzVector& GetRadiated() const { return radiated_; }

    const Geant4DecayTally& GetTally() const { return tally_; }

    void ResetTally() { tally_.Reset(); }

    const Geant4DecayConfig& GetConfig() const { return config_; }

    G4ExcitationHandler& GetHandler() { return *handler_; }

  private:
    Geant4DecayConfig config_;
    std::unique_ptr<G4ExcitationHandler> handler_;
    LorentzVector radiated_;
    Geant4DecayTally tally_;
  };

}

#endif
