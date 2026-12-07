#pragma once
// Read-only balance diagnostics. No solver state, coefficients or stages are changed.
#include "v50/gas.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <vector>

class MassAudit {
    struct PipeAccum {
        double initial=0, signed_sum=0, source_sum=0, abs_step_sum=0;
        double max_cumulative=0, max_cell_step=0, max_cell_rate=0;
        std::vector<double> cell_cumulative;
    };
    const v50::gas::Network& net;
    std::vector<PipeAccum> acc;
    std::ofstream history, pipes, cells;
    double max_crosscheck=0, max_source_crosscheck=0, total_initial=0;
    static double source(double m,double rho,double f,double diameter,double area) {
        return f*m*std::abs(m)/(2*diameter*area*rho);
    }
public:
    MassAudit(const v50::gas::Network& n,const std::vector<v50::gas::State>& states,
              const std::filesystem::path& out):net(n),acc(states.size()),
              history(out/"mass_history.csv"),pipes(out/"pipe_mass_summary.csv"),
              cells(out/"cell_mass_summary.csv") {
        if(!net.eos || net.mixture_eos || net.options.include_gravity)
            throw std::runtime_error("MassAudit source decomposition requires fixed-composition EOS and gravity=false");
        if(states.size()!=net.pipes.size())
            throw std::runtime_error("MassAudit state/pipe count mismatch");
        for(std::size_t k=0;k<states.size();++k) {
            const auto& p=net.pipes[k];const auto& s=states[k];
            if(p.friction_model!=v50::gas::FrictionModel::Fixed || p.efficiency!=1.)
                throw std::runtime_error("MassAudit source decomposition requires fixed Darcy friction and efficiency=1");
            if(!s.y.empty() || s.pressure.size()<2 || s.pressure.size()!=s.mass_flow.size() || !(s.area>0&&s.dx>0))
                throw std::runtime_error("MassAudit requires valid fixed-composition nodal pipe states");
        }
        history<<std::setprecision(17)<<"time_s,pipe,mass_increment_kg,net_boundary_increment_kg,residual_kg,cumulative_residual_kg,source_correction_kg,cumulative_source_correction_kg,non_source_remainder_kg,cell_residual_abs_sum_kg,max_cell_residual_kg,max_normalized_cell_residual_kg_m3_s\n";
        pipes<<std::setprecision(17)<<"pipe,initial_mass_kg,cumulative_residual_kg,cumulative_source_correction_kg,cumulative_non_source_remainder_kg,max_abs_cumulative_residual_kg,sum_abs_cell_cumulative_kg,sum_step_cell_abs_residual_kg,max_cell_step_residual_kg,max_normalized_cell_residual_kg_m3_s\n";
        cells<<std::setprecision(17)<<"pipe,cell,x_mid_m,cumulative_residual_kg\n";
        for(std::size_t k=0;k<states.size();++k) {
            const auto& s=states[k]; auto& a=acc[k];
            a.cell_cumulative.assign(s.pressure.size()-1,0);
            for(std::size_t j=0;j<s.pressure.size();++j)
                a.initial+=s.area*s.dx*(j==0||j+1==s.pressure.size()?.5:1.)*net.eos->evaluate(s.pressure[j]).density;
            total_initial+=a.initial;
        }
    }
    void step(const std::vector<v50::gas::State>& old,const v50::gas::Solver& solver,double dt) {
        if(!(dt>0) || !std::isfinite(dt)) throw std::runtime_error("MassAudit requires positive finite dt");
        double global=0, global_source=0;
        for(std::size_t k=0;k<old.size();++k) {
            const auto& o=old[k];const auto& s=solver.state()[k];auto& a=acc[k];
            const auto& p=net.pipes[k];
            std::vector<double> drho(s.pressure.size()),delta_source(s.pressure.size());
            for(std::size_t j=0;j<s.pressure.size();++j) {
                // The EOS analytical PCHIP density difference avoids subtraction of two large inventories.
                drho[j]=net.eos->density_change(o.pressure[j],s.pressure[j]);
                delta_source[j]=source(s.mass_flow[j],net.eos->evaluate(s.pressure[j]).density,p.friction,p.diameter,s.area)
                               -source(o.mass_flow[j],net.eos->evaluate(o.pressure[j]).density,p.friction,p.diameter,s.area);
            }
            double mass_change=0,pipe_residual=0,source_correction=0,cell_abs_sum=0,cell_max=0,rate_max=0;
            for(std::size_t j=0;j+1<s.pressure.size();++j) {
                const double dm=.5*s.area*s.dx*(drho[j]+drho[j+1]);
                const double flux=.5*dt*(o.mass_flow[j]+s.mass_flow[j]-o.mass_flow[j+1]-s.mass_flow[j+1]);
                const double residual=dm-flux;
                const double source_term=-.25*dt*dt*(delta_source[j+1]-delta_source[j]);
                mass_change+=dm;pipe_residual+=residual;source_correction+=source_term;
                a.cell_cumulative[j]+=residual;
                cell_abs_sum+=std::abs(residual);cell_max=std::max(cell_max,std::abs(residual));
                rate_max=std::max(rate_max,std::abs(residual)/(s.area*s.dx*dt));
            }
            const double flux=.5*dt*(o.mass_flow.front()+s.mass_flow.front()-o.mass_flow.back()-s.mass_flow.back());
            a.signed_sum+=pipe_residual;a.source_sum+=source_correction;a.abs_step_sum+=cell_abs_sum;
            a.max_cumulative=std::max(a.max_cumulative,std::abs(a.signed_sum));
            a.max_cell_step=std::max(a.max_cell_step,cell_max);a.max_cell_rate=std::max(a.max_cell_rate,rate_max);
            global+=pipe_residual;global_source+=source_correction;
            history<<solver.diagnostics().time<<','<<s.id<<','<<mass_change<<','<<flux<<','<<pipe_residual<<','<<a.signed_sum<<','<<source_correction<<','<<a.source_sum<<','<<pipe_residual-source_correction<<','<<cell_abs_sum<<','<<cell_max<<','<<rate_max<<'\n';
        }
        max_crosscheck=std::max(max_crosscheck,std::abs(global-solver.diagnostics().physical_mass_residual));
        max_source_crosscheck=std::max(max_source_crosscheck,std::abs(global_source-solver.diagnostics().crossed_source_correction));
    }
    void finish(const std::vector<v50::gas::State>& states,const std::filesystem::path& out) {
        for(std::size_t k=0;k<states.size();++k) {
            const auto& a=acc[k];double spatial_abs=0;
            for(std::size_t j=0;j<a.cell_cumulative.size();++j) {
                spatial_abs+=std::abs(a.cell_cumulative[j]);
                cells<<states[k].id<<','<<j<<','<<(j+.5)*states[k].dx<<','<<a.cell_cumulative[j]<<'\n';
            }
            pipes<<states[k].id<<','<<a.initial<<','<<a.signed_sum<<','<<a.source_sum<<','<<a.signed_sum-a.source_sum<<','<<a.max_cumulative<<','<<spatial_abs<<','<<a.abs_step_sum<<','<<a.max_cell_step<<','<<a.max_cell_rate<<'\n';
        }
        std::ofstream check(out/"mass_audit_check.json");
        check<<std::setprecision(17)<<"{\n  \"initial_mass_kg\": "<<total_initial
             <<",\n  \"max_global_step_crosscheck_kg\": "<<max_crosscheck
             <<",\n  \"max_source_step_crosscheck_kg\": "<<max_source_crosscheck<<"\n}\n";
    }
};
