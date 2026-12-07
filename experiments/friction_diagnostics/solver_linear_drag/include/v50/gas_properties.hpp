#pragma once
#include <cstddef>
#include <string>
#include <vector>

namespace v50::gas {
// Metadata describes the supplied density law; a provider name is not validation.
struct EosMetadata {
    std::string identifier,provider,provenance;
    double temperature_k=0,molar_mass_kg_mol=0;
    std::string composition;
};
struct EosPoint {
    double density=0;                    // kg/m^3
    double drho_dp=0;                    // kg/(m^3 Pa), positive isothermal susceptibility
    double isothermal_speed_squared=0;   // (dp/drho)_T, m^2/s^2; not p/rho
};
class IsothermalEOS {
public:
    static IsothermalEOS ideal(EosMetadata);
    static IsothermalEOS tabulated(EosMetadata,std::vector<double> pressure_pa,
                                  std::vector<double> density_kg_m3);
    EosPoint evaluate(double pressure_pa) const;
    // Signed integrals/differences, evaluated segmentwise without subtracting
    // large pressure-independent primitive values. Both limits must be in range.
    double density_integral(double p0,double p1) const; // integral rho(p) dp
    double density_change(double p0,double p1) const;   // rho(p1)-rho(p0)
    const EosMetadata& metadata() const {return metadata_;}
    double pressure_min() const;
    double pressure_max() const;
    bool is_ideal() const {return ideal_;}
private:
    IsothermalEOS()=default;
    struct Segment {double a,b,c,d;}; // rho=a+b*t+c*t^2+d*t^3, t in [0,1]
    EosMetadata metadata_;
    bool ideal_=false;
    double susceptibility_=0;
    std::vector<double> pressure_,density_;
    std::vector<Segment> segments_;
    void check_pressure(double) const;
    std::size_t segment(double) const;
    long double interval_quantity(double p0,double p1,bool integral) const;
};
struct DarcySource {
    double value=0,d_mass_flow=0,d_pressure=0;
};
// S=f M|M|/(2 D A rho(p)), with fixed nonnegative Darcy f. No empirical
// efficiency, viscosity model, unsteady friction, or convective inertia here.
DarcySource fixed_darcy_source(const IsothermalEOS&,double pressure_pa,
                              double mass_flow_kg_s,double diameter_m,
                              double area_m2,double friction_factor);
}
