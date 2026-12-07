#pragma once
#include <string>
#include <vector>

namespace v50 {
// SI time and values; linear interpolation without extrapolation.
struct TurbineSeries {
    std::vector<double> times, values;
    double at(double time) const;
};
// Unit quantities use n in rpm, D in m and H in m:
// n11=n*D/sqrt(H), Q11=Q/(D^2*sqrt(H)), T11=tau/(rho*D^3*H).
// These dimensional unit quantities must not be confused with IEC factors
// normalized using sqrt(gH). Rows are gate-major, columns are n11-major.
struct TurbineMap {
    std::vector<double> speed_factors, openings;
    std::vector<double> discharge_factors, torque_factors;
};
struct Turbine {
    int id=0, upstream_node=0, downstream_node=0;
    double runner_diameter=1, inlet_area=1, outlet_area=1;
    double inertia=1, initial_omega=1, initial_flow=0;
    double viscous_drag=0; // resisting torque = coefficient * omega
    TurbineSeries opening, electrical_torque; // gate fraction and N m
    TurbineMap map;
};
struct TurbineEvaluation {
    double head=0, unit_speed=0, flow=0, torque=0;
    double dflow_dhead=0, dflow_domega=0;
    double dtorque_dhead=0, dtorque_domega=0;
};
void validate_turbine(const Turbine&, double duration);
// Positive head, positive speed, forward generating quadrant only. Throws
// on table extrapolation or a non-passive evaluated operating point.
// Gate=0 has exactly zero flow/torque, a declared ideal shut-off assumption.
TurbineEvaluation evaluate_turbine(const Turbine&, double total_head,
                                  double omega, double gate, double density,
                                  double gravity);
double turbine_total_head(const Turbine&, double upstream_head,
                          double downstream_head, double flow, double gravity);
struct TurbineState {
    int id=0;
    double upstream_head=0, downstream_head=0, total_head=0;
    double flow=0, omega=0, gate=0;
    double hydraulic_torque=0, electrical_torque=0, drag_torque=0;
    double hydraulic_power=0, shaft_power=0, electrical_power=0, drag_power=0;
    double kinetic_energy=0;
    double step_shaft_work=0, step_electrical_work=0, step_drag_work=0;
    double step_kinetic_energy_change=0, rotor_energy_residual=0;
};
}
