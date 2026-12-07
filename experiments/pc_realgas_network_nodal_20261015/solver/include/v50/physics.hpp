#pragma once
#include "v50/model.hpp"
namespace v50 {
double darcy_factor(double reynolds,double relative_roughness);
double valve_opening(const Valve&,double time);
// Solve resistance*q*abs(q)+B*q=delta_head, B>0, resistance>=0.
double resistance_flow(double delta_head,double B,double resistance);
double zielke_weight(double dimensionless_time);
// Acceleration (m/s^2), positive for positive recent velocity acceleration.
double zielke_acceleration(const std::vector<double>& velocity_changes,
                          double dt,double diameter,double viscosity);
double brunone_acceleration(double u,double old_u,double gradient,double dt,
                            double wave_speed,double reynolds,double coefficient=-1);
struct StorageSolution {double head=0,volume=0,rate=0,leak=0;};
// q_out sum = admittance*head-characteristic_sum. Volume grows when liquid leaves.
StorageSolution solve_storage(double admittance,double characteristic_sum,double demand,
    double old_volume,double old_rate,double vapor_head,double dt,double weight,
    bool cavitation,double leak_cd_area=0,double leak_elevation=0,double gravity=9.81);
struct PumpSolution {double flow=0,alpha=1,head_gain=0; bool check_closed=false;};
// Head available downstream = source_head + head_gain - B_total*q.
// Solve delta_head+B_total*q=head_gain and rotor equation during trip.
PumpSolution solve_pump(const Pump&,double delta_head,double B_total,double old_alpha,
                        double old_flow,double dt,double time,double density,double gravity);
}
