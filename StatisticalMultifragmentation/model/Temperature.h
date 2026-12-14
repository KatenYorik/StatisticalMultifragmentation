#ifndef MULTIFRAGMENTATION_TEMPERATURE_H
#define MULTIFRAGMENTATION_TEMPERATURE_H

#include "StatisticalMultifragmentation/util/DataTypes.h"

namespace smm {

  class Parameters;

  class Temperature {
  public:
    Temperature(const Parameters& parameters, MultifragmentationFloat temperature);

    MultifragmentationFloat GetValue() const { return value_; }

    MultifragmentationFloat GetValueSqr() const { return valueSqr_; }

    MultifragmentationFloat GetCriticalTemp() const { return criticalTemp_; }

    bool IsColdFragmentation() const { return coldFragmentation_; }

    bool IsAboveCritical() const { return !coldFragmentation_ && value_ >= criticalTemp_; }

    MultifragmentationFloat GetBeta() const { return beta_; }

    MultifragmentationFloat GetDBetaDT() const { return dBetaDT_; }

    MultifragmentationFloat GetSurfaceEnergyPerA23() const { return surfaceEnergyPerA23_; }

    MultifragmentationFloat GetSurfaceEntropyPerA23() const { return surfaceEntropyPerA23_; }

    MultifragmentationFloat GetSurfaceHeatCapacityPerA23() const { return surfaceHeatCapacityPerA23_; }

    MultifragmentationFloat GetThermalWavelength() const { return thermalWavelength_; }

  private:
    MultifragmentationFloat value_ = 0;
    MultifragmentationFloat valueSqr_ = 0;
    MultifragmentationFloat criticalTemp_ = 0;
    MultifragmentationFloat beta_ = 0;
    MultifragmentationFloat dBetaDT_ = 0;
    MultifragmentationFloat surfaceEnergyPerA23_ = 0;
    MultifragmentationFloat surfaceEntropyPerA23_ = 0;
    MultifragmentationFloat surfaceHeatCapacityPerA23_ = 0;
    MultifragmentationFloat thermalWavelength_ = 0;
    bool coldFragmentation_ = false;
  };

}

#endif
