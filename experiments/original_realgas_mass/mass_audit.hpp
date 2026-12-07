#pragma once
// External observer for ORIGINAL PRC only: no solver state is modified.
#include "v50/gas.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <vector>

class MassAudit {
    struct Acc {
        double initial=0, mass_change=0, lo=0, hi=0, residual=0, source=0, density=0, unequal=0;
        double max_residual=0, throughput=0, max_identity=0, max_local_rate=0;
    };
    const v50::gas::Network& net;
    std::vector<Acc> accum;
    std::ofstream history, summary;
    double max_global_check=0, max_source_check=0, max_corrected_check=0;
    double source(std::size_t k,double m,double p) const {
        const auto& pipe=net.pipes[k];
        const double area=3.1415926535897932384626433832795*pipe.diameter*pipe.diameter/4;
        return pipe.friction*m*std::abs(m)/(2*pipe.diameter*area*net.eos->evaluate(p).density);
    }
public:
    MassAudit(const v50::gas::Network& n,const std::vector<v50::gas::State>& states,
              const std::filesystem::path& out):net(n),accum(states.size()),
              history(out/"mass_history.csv"),summary(out/"pipe_mass_summary.csv") {
        using namespace v50::gas;
        if(!n.eos || n.mixture_eos || n.options.include_gravity || n.options.property_update!=PropertyUpdate::FrozenFoot)
            throw std::runtime_error("Observer requires original PRC, fixed-composition EOS and no gravity");
        history<<std::setprecision(17)<<"time_s,dt_s,pipe,mass_increment_kg,net_boundary_increment_kg,residual_kg,cumulative_residual_kg,cumulative_mass_change_kg,source_correction_kg,density_correction_kg,unequal_coefficient_correction_kg,closure_remainder_kg,max_local_closure_remainder_kg,max_local_residual_rate_kg_m3_s,throughput_increment_kg\n";
        summary<<std::setprecision(17)<<"pipe,initial_mass_kg,inventory_excursion_kg,max_abs_cumulative_residual_kg,cumulative_residual_kg,cumulative_source_correction_kg,cumulative_density_correction_kg,cumulative_unequal_correction_kg,throughput_kg,max_local_closure_remainder_kg,max_local_residual_rate_kg_m3_s\n";
        for(std::size_t k=0;k<states.size();++k) {
            const auto& s=states[k];const auto& p=n.pipes[k];
            if(p.friction_model!=FrictionModel::Fixed || p.efficiency!=1. || !s.y.empty())
                throw std::runtime_error("Observer requires fixed Darcy and efficiency one");
            for(std::size_t j=0;j<s.pressure.size();++j)
                accum[k].initial+=s.area*s.dx*(j==0||j+1==s.pressure.size()?.5:1.)*n.eos->evaluate(s.pressure[j]).density;
        }
    }
    void step(const std::vector<v50::gas::State>& old,const v50::gas::Solver& solver,double dt) {
        if(!(dt>0))throw std::runtime_error("nonpositive dt");
        double global=0,global_source=0,global_density=0,global_unequal=0;
        for(std::size_t k=0;k<old.size();++k) {
            const auto& o=old[k];const auto& s=solver.state()[k];auto& a=accum[k];
            double dm=0,res=0,src=0,den=0,unequal=0,local_closure=0,rate=0;
            std::vector<double> drho(s.pressure.size()),chi(s.pressure.size()),dp(s.pressure.size()),ds(s.pressure.size());
            for(std::size_t j=0;j<s.pressure.size();++j) {
                drho[j]=net.eos->density_change(o.pressure[j],s.pressure[j]);
                chi[j]=net.eos->evaluate(o.pressure[j]).drho_dp;
                dp[j]=s.pressure[j]-o.pressure[j];
                ds[j]=source(k,s.mass_flow[j],s.pressure[j])-source(k,o.mass_flow[j],o.pressure[j]);
            }
            for(std::size_t j=0;j+1<s.pressure.size();++j) {
                const double d=.5*s.area*s.dx*(drho[j]+drho[j+1]);
                const double flux=.5*dt*(o.mass_flow[j]+s.mass_flow[j]-o.mass_flow[j+1]-s.mass_flow[j+1]);
                const double r=d-flux,cs=-.25*dt*dt*(ds[j+1]-ds[j]);
                const double cd=.5*s.area*s.dx*(drho[j]-chi[j]*dp[j]+drho[j+1]-chi[j+1]*dp[j+1]);
                const double cu=.25*s.area*s.dx*(chi[j]-chi[j+1])*(dp[j]-dp[j+1]);
                dm+=d;res+=r;src+=cs;den+=cd;unequal+=cu;
                local_closure=std::max(local_closure,std::abs(r-cs-cd-cu));
                rate=std::max(rate,std::abs(r)/(s.area*s.dx*dt));
            }
            const double flux=.5*dt*(o.mass_flow.front()+s.mass_flow.front()-o.mass_flow.back()-s.mass_flow.back());
            // Mean of absolute throughputs at the two ends, integrated in time.
            const double throughput=.25*dt*(std::abs(o.mass_flow.front())+std::abs(s.mass_flow.front())+std::abs(o.mass_flow.back())+std::abs(s.mass_flow.back()));
            a.mass_change+=dm;a.lo=std::min(a.lo,a.mass_change);a.hi=std::max(a.hi,a.mass_change);
            a.residual+=res;a.source+=src;a.density+=den;a.unequal+=unequal;a.throughput+=throughput;
            a.max_residual=std::max(a.max_residual,std::abs(a.residual));a.max_identity=std::max(a.max_identity,local_closure);a.max_local_rate=std::max(a.max_local_rate,rate);
            global+=res;global_source+=src;global_density+=den;global_unequal+=unequal;
            history<<solver.diagnostics().time<<','<<dt<<','<<s.id<<','<<dm<<','<<flux<<','<<res<<','<<a.residual<<','<<a.mass_change<<','<<src<<','<<den<<','<<unequal<<','<<res-src-den-unequal<<','<<local_closure<<','<<rate<<','<<throughput<<'\n';
        }
        const auto& d=solver.diagnostics();
        max_global_check=std::max(max_global_check,std::abs(global-d.physical_mass_residual));
        max_source_check=std::max(max_source_check,std::abs(global_source-d.crossed_source_correction));
        max_corrected_check=std::max(max_corrected_check,std::abs(global-global_source-global_density-global_unequal-d.corrected_mass_residual));
    }
    void finish(const std::vector<v50::gas::State>& states,const std::filesystem::path& out) {
        for(std::size_t k=0;k<states.size();++k) {
            const auto& a=accum[k];
            summary<<states[k].id<<','<<a.initial<<','<<a.hi-a.lo<<','<<a.max_residual<<','<<a.residual<<','<<a.source<<','<<a.density<<','<<a.unequal<<','<<a.throughput<<','<<a.max_identity<<','<<a.max_local_rate<<'\n';
        }
        std::ofstream check(out/"mass_audit_check.json");
        check<<std::setprecision(17)<<"{\"max_global_step_crosscheck_kg\":"<<max_global_check
             <<",\"max_source_step_crosscheck_kg\":"<<max_source_check
             <<",\"max_corrected_step_crosscheck_kg\":"<<max_corrected_check<<"}\n";
    }
};
