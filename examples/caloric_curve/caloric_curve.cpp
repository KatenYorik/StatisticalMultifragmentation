#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include <CLHEP/Random/Random.h>

#include "G4NucleiProperties.hh"

#include "StatisticalMultifragmentation/StatisticalMultifragmentation.h"
#include "StatisticalMultifragmentation/model/Parameters.h"

#ifdef SMM_WITH_GEANT4_DECAY
#include "G4DeexPrecoParameters.hh"
#include "G4NuclearLevelData.hh"

#include "StatisticalMultifragmentation/decay/Geant4Decay.h"
#endif

using namespace smm;

namespace {
  struct Options {
    int A0 = 197;
    int Z0 = 79;
    double emin = 1.;
    double emax = 16.;
    double estep = 1.;
    long events = 2000;
    long seed = 12345;
    std::string preset = "fortran_eps";
    bool decay = false;
    std::string out = "caloric.csv";
  };

  void Usage(FILE* stream) {
    std::fprintf(stream,
                 "usage: caloric_curve [--A0 197] [--Z0 79] [--emin 1] [--emax 16] [--estep 1] [--events 2000]\n"
                 "                     [--seed 12345] [--preset article|fortran|fortran_eps|botvina5] [--decay]\n"
                 "                     [--out caloric.csv]\n");
  }

  Options Parse(int argc, char** argv) {
    Options opt;
    for (int i = 1; i < argc; ++i) {
      const std::string key = argv[i];
      if (key == "--decay") {
        opt.decay = true;
        continue;
      }
      if (key == "--help" || key == "-h") {
        Usage(stdout);
        std::exit(0);
      }
      if (i + 1 >= argc) {
        Usage(stderr);
        std::exit(1);
      }
      const char* value = argv[++i];
      if (key == "--A0") {
        opt.A0 = std::atoi(value);
      } else if (key == "--Z0") {
        opt.Z0 = std::atoi(value);
      } else if (key == "--emin") {
        opt.emin = std::atof(value);
      } else if (key == "--emax") {
        opt.emax = std::atof(value);
      } else if (key == "--estep") {
        opt.estep = std::atof(value);
      } else if (key == "--events") {
        opt.events = std::atol(value);
      } else if (key == "--seed") {
        opt.seed = std::atol(value);
      } else if (key == "--preset") {
        opt.preset = value;
      } else if (key == "--out") {
        opt.out = value;
      } else {
        Usage(stderr);
        std::exit(1);
      }
    }
    if (opt.A0 < 2 || opt.Z0 < 1 || opt.Z0 >= opt.A0 || opt.estep <= 0. || opt.emin < 0. || opt.events < 1) {
      Usage(stderr);
      std::exit(1);
    }
    return opt;
  }

  Parameters MakePreset(const std::string& name) {
    if (name == "article") { return presets::Article(); }
    if (name == "fortran") { return presets::FortranReference(); }
    if (name == "botvina5") { return presets::BotvinaFig5(); }
    if (name == "fortran_eps") {
      ParametersConfig config;
      config.levelDensity = std::make_shared<const FortranLevelDensity>(config.epsilon0);
      return Parameters(config);
    }
    throw std::invalid_argument("unknown preset: " + name);
  }

  double Seconds(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  }

  struct Point {
    double sumT = 0.;
    double sumT2 = 0.;
    long withTemperature = 0;
    double multiplicity = 0.;
    double maxCharge = 0.;
    double boundCharge = 0.;
    long helium3 = 0;
    long helium4 = 0;
    long lithium6 = 0;
    long lithium7 = 0;
    double breakUpTime = 0.;
    double decayTime = 0.;

    void Count(const ParticleVector& products) {
      for (const Particle& p : products) {
        const int a = MultifragmentationInt(p.GetAtomicMass());
        const int z = MultifragmentationInt(p.GetChargeNumber());
        if (z == 2 && a == 3) { ++helium3; }
        if (z == 2 && a == 4) { ++helium4; }
        if (z == 3 && a == 6) { ++lithium6; }
        if (z == 3 && a == 7) { ++lithium7; }
      }
    }
  };

  void HeLiTemperature(const Point& point, double& value, double& error) {
    value = std::numeric_limits<double>::quiet_NaN();
    error = std::numeric_limits<double>::quiet_NaN();
    if (point.helium3 == 0 || point.helium4 == 0 || point.lithium6 == 0 || point.lithium7 == 0) { return; }
    const double ratio = (double(point.lithium6) / double(point.lithium7)) / (double(point.helium3) / double(point.helium4));
    const double logarithm = std::log(2.18 * ratio);
    if (logarithm <= 0.) { return; }
    value = 16. / logarithm;
    error = value * value / 16.
            * std::sqrt(1. / double(point.helium3) + 1. / double(point.helium4) + 1. / double(point.lithium6)
                        + 1. / double(point.lithium7));
  }
}

int main(int argc, char** argv) {
  const Options opt = Parse(argc, argv);

  parameters = MakePreset(opt.preset);
#ifdef SMM_WITH_GEANT4_DECAY
  Geant4Decay::PrepareParticles();
  G4NuclearLevelData::GetInstance()->GetParameters()->SetVerbose(0);
#else
  if (opt.decay) {
    std::fprintf(stderr, "--decay needs smm::Geant4Decay, which this build does not have"
                         " (Geant4 without G4FermiBreakUpAN, see SMM_GEANT4_DECAY)\n");
    return 1;
  }
#endif
  CLHEP::HepRandom::setTheSeed(opt.seed);

  StatisticalMultifragmentation model;
#ifdef SMM_WITH_GEANT4_DECAY
  std::unique_ptr<Geant4Decay> decay;
  if (opt.decay) { decay = std::make_unique<Geant4Decay>(); }
#endif

  FILE* out = std::fopen(opt.out.c_str(), "w");
  if (out == nullptr) {
    std::fprintf(stderr, "cannot open %s\n", opt.out.c_str());
    return 1;
  }
  std::fprintf(out, "# source (%d, %d), %ld events per point, seed %ld\n", opt.A0, opt.Z0, opt.events, opt.seed);
  std::fprintf(out, "# preset %s: %s\n", opt.preset.c_str(), parameters.GetLabel().c_str());
  std::fprintf(out, "# T_HeLi = 16/ln(2.18 R) from %s\n",
               opt.decay ? "final products (Geant4 de-excitation, Fermi AN)" : "primary fragments (no de-excitation)");
  std::fprintf(out, "E_per_A,events,T,T_err,M,Z_max,Z_bound,T_HeLi,T_HeLi_err\n");

  const double groundState = G4NucleiProperties::GetNuclearMass(opt.A0, opt.Z0);
  for (long k = 0;; ++k) {
    const double energyPerNucleon = opt.emin + double(k) * opt.estep;
    if (energyPerNucleon > opt.emax + 1e-9) { break; }
    const Particle source(AtomicMass(MultifragmentationUInt(opt.A0)), ChargeNumber(MultifragmentationUInt(opt.Z0)),
                          LorentzVector(0., 0., 0., groundState + energyPerNucleon * opt.A0));

    Point point;
    for (long i = 0; i < opt.events; ++i) {
      auto start = std::chrono::steady_clock::now();
      const ParticleVector primaries = model.BreakItUp(source);
      point.breakUpTime += Seconds(start);

      const double temperature = model.GetLastTemperature();
      if (temperature > 0.) {
        point.sumT += temperature;
        point.sumT2 += temperature * temperature;
        ++point.withTemperature;
      }
      point.multiplicity += double(primaries.size());
      int maxCharge = 0;
      for (const Particle& p : primaries) {
        const int z = MultifragmentationInt(p.GetChargeNumber());
        maxCharge = std::max(maxCharge, z);
        if (z >= 2) { point.boundCharge += z; }
      }
      point.maxCharge += maxCharge;

#ifdef SMM_WITH_GEANT4_DECAY
      if (decay) {
        start = std::chrono::steady_clock::now();
        const ParticleVector products = decay->Decay(primaries);
        point.decayTime += Seconds(start);
        point.Count(products);
        continue;
      }
#endif
      point.Count(primaries);
    }

    const double n = double(opt.events);
    const double nT = double(point.withTemperature);
    const double meanT = nT > 0. ? point.sumT / nT : std::numeric_limits<double>::quiet_NaN();
    const double errorT = nT > 1. ? std::sqrt(std::max(0., point.sumT2 / nT - meanT * meanT) / (nT - 1.))
                                  : std::numeric_limits<double>::quiet_NaN();
    double heli = 0., heliError = 0.;
    HeLiTemperature(point, heli, heliError);
    std::fprintf(out, "%.4f,%ld,%.5f,%.5f,%.4f,%.4f,%.4f,%.5f,%.5f\n", energyPerNucleon, point.withTemperature, meanT,
                 errorT, point.multiplicity / n, point.maxCharge / n, point.boundCharge / n, heli, heliError);
    std::fflush(out);
    std::fprintf(stderr, "E*/A = %6.2f MeV: T = %.3f MeV, <M> = %6.2f, T_HeLi = %.3f MeV; %.3f ms/event break-up",
                 energyPerNucleon, meanT, point.multiplicity / n, heli, 1e3 * point.breakUpTime / n);
    if (opt.decay) { std::fprintf(stderr, ", %.3f ms/event de-excitation", 1e3 * point.decayTime / n); }
    std::fprintf(stderr, "\n");
  }

  std::fclose(out);
  return 0;
}
