#pragma once
#include "v50/gas_properties.hpp"
#include <vector>

namespace v50::gas {
// Experimental isothermal binary-mixture closure. y is H2 mole fraction;
// density PCHIP and its derivative are interpolated linearly in y.
class MixtureIsothermalEOS {
public:
    static MixtureIsothermalEOS ideal(EosMetadata,double base_molar_mass,double h2_molar_mass,double gas_constant);
    static MixtureIsothermalEOS tabulated(EosMetadata,double base_molar_mass,double h2_molar_mass,
        std::vector<double> y,std::vector<double> p,std::vector<std::vector<double>> rho);
    EosPoint evaluate(double pressure,double y) const;
    double density_change(double p0,double p1,double y) const;
    double mass_fraction(double y) const;
    double mole_fraction(double w) const;
    double pressure_min() const;
    double pressure_max() const;
    double y_min() const {return ideal_?0:y_.front();}
    double y_max() const {return ideal_?1:y_.back();}
    double base_molar_mass() const {return mb_;}
    double hydrogen_molar_mass() const {return mh_;}
    const EosMetadata& metadata() const {return metadata_;}
private:
    EosMetadata metadata_;
    bool ideal_=false;
    double mb_=0,mh_=0,rt_=0;
    std::vector<double> y_;
    std::vector<IsothermalEOS> planes_;
    std::size_t bracket(double) const;
};
}
