#include "StatisticalMultifragmentation/decay/Geant4Decay.h"

#include "G4Alpha.hh"
#include "G4Deuteron.hh"
#include "G4Electron.hh"
#include "G4ExcitationHandler.hh"
#include "G4FermiBreakUpAN.hh"
#include "G4FermiBreakUpVI.hh"
#include "G4Fragment.hh"
#include "G4Gamma.hh"
#include "G4GenericIon.hh"
#include "G4He3.hh"
#include "G4DeexPrecoParameters.hh"
#include "G4Lambda.hh"
#include "G4NuclearLevelData.hh"
#include "G4VEvaporation.hh"
#include "G4Neutron.hh"
#include "G4ParticleTable.hh"
#include "G4Positron.hh"
#include "G4ProcessManager.hh"
#include "G4Proton.hh"
#include "G4ReactionProduct.hh"
#include "G4ReactionProductVector.hh"
#include "G4Triton.hh"

#include <cmath>
#include <stdexcept>

namespace smm {

  void Geant4Decay::PrepareParticles() {
    G4Gamma::Definition();
    G4Electron::Definition();
    G4Positron::Definition();
    G4Neutron::Definition();
    G4Proton::Definition();
    G4Deuteron::Definition();
    G4Triton::Definition();
    G4He3::Definition();
    G4Alpha::Definition();
    G4Lambda::Definition();
    G4ParticleDefinition* genericIon = G4GenericIon::Definition();
    if (genericIon->GetProcessManager() == nullptr) {
      if (genericIon->GetParticleDefinitionID() < 0) { genericIon->SetParticleDefinitionID(); }
      genericIon->SetProcessManager(new G4ProcessManager(genericIon));
    }
    G4ParticleTable* table = G4ParticleTable::GetParticleTable();
    if (!table->GetReadiness()) { table->SetReadiness(); }
  }

  Geant4Decay::Geant4Decay(const Geant4DecayConfig& config)
    : config_(config)
  {
    PrepareParticles();
    const bool an = config_.fermiModel == Geant4FermiModel::AN;
    G4NuclearLevelData::GetInstance()->GetParameters()->SetFermiBreakUpType(an ? bModelAN : bModelVI);
    handler_ = std::make_unique<G4ExcitationHandler>();
    if (an) {
      handler_->SetFermiModel(new G4FermiBreakUpAN());
    } else {
      handler_->SetFermiModel(new G4FermiBreakUpVI());
    }
    handler_->Initialise();
    const G4VFermiBreakUp* inHandler = handler_->GetFermiModel();
    const G4VFermiBreakUp* inEvaporation = handler_->GetEvaporation()->GetFermiBreakUp();
    const bool ok = an ? (dynamic_cast<const G4FermiBreakUpAN*>(inHandler) != nullptr
                          && dynamic_cast<const G4FermiBreakUpAN*>(inEvaporation) != nullptr)
                       : (dynamic_cast<const G4FermiBreakUpVI*>(inHandler) != nullptr
                          && dynamic_cast<const G4FermiBreakUpVI*>(inEvaporation) != nullptr);
    if (!ok || inHandler != inEvaporation) {
      throw std::logic_error("smm::Geant4Decay: G4ExcitationHandler does not use the requested Fermi break-up model");
    }
  }

  Geant4Decay::~Geant4Decay() = default;

  ParticleVector Geant4Decay::Decay(const Particle& fragment) {
    radiated_ = LorentzVector();
    ParticleVector products;
    DecayInto(fragment, products);
    return products;
  }

  ParticleVector Geant4Decay::Decay(const ParticleVector& fragments) {
    radiated_ = LorentzVector();
    ParticleVector products;
    for (const Particle& fragment : fragments) { DecayInto(fragment, products); }
    return products;
  }

  void Geant4Decay::DecayInto(const Particle& fragment, ParticleVector& products) {
    ++tally_.fragments;
    const auto A = MultifragmentationInt(fragment.GetAtomicMass());
    const auto Z = MultifragmentationInt(fragment.GetChargeNumber());
    if (A <= 1) {
      products.push_back(fragment);
      ++tally_.nuclei;
      return;
    }
    ++tally_.handlerCalls;
    const G4Fragment initial(A, Z, fragment.GetMomentum());
    G4ReactionProductVector* result = handler_->BreakItUp(initial);
    for (G4ReactionProduct* product : *result) {
      const G4ParticleDefinition* definition = product->GetDefinition();
      const LorentzVector momentum(product->GetMomentum(), product->GetTotalEnergy());
      const G4int baryons = definition->GetBaryonNumber();
      if (baryons > 0) {
        const auto charge = G4int(std::lround(definition->GetPDGCharge() / CLHEP::eplus));
        products.emplace_back(AtomicMass(MultifragmentationUInt(baryons)), ChargeNumber(MultifragmentationUInt(charge)),
                              momentum);
        ++tally_.nuclei;
        const MultifragmentationFloat excitation = products.back().GetExcitationEnergy();
        if (excitation > 0.) {
          ++tally_.excitedNuclei;
          tally_.residualExcitation += excitation;
        }
      } else if (definition == G4Gamma::Definition()) {
        ++tally_.gammas;
        tally_.gammaEnergy += momentum.e();
        radiated_ += momentum;
      } else if (definition == G4Electron::Definition()) {
        ++tally_.electrons;
        tally_.electronEnergy += momentum.e();
        radiated_ += momentum;
      } else {
        ++tally_.others;
        radiated_ += momentum;
      }
      delete product;
    }
    delete result;
  }

}
