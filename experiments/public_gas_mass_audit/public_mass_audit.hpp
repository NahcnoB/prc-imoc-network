#pragma once
// Observer only. Original frozen solver and numerical equations are unchanged.
#include "v50/gas.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <vector>

class PublicMassAudit {
    using Solver=v50::gas::Solver;
    using State=v50::gas::State;
    using CompressorState=v50::gas::CompressorState;
    struct Acc {
        long double mass0=0,mass=0,min_mass=0,max_mass=0,residual=0,source=0,throughput=0;
        double max_residual=0,max_residual_time=0,max_cell_rate=0,max_density_rate=0;
    };
    const v50::gas::Network& n;
    std::vector<State> old;
    std::vector<CompressorState> old_comp;
    std::vector<Acc> acc;
    std::map<std::string,std::size_t> node;
    std::filesystem::path dir;
    std::ofstream pipes,global,compressors;
    double b2=0,old_time=0,max_global_crosscheck=0,max_source_crosscheck=0,max_telescoping=0;
    long double cumulative_global=0,cumulative_junction=0,cumulative_junction_abs=0;
    long double cumulative_pipe=0,cumulative_source=0,mass0=0;
    double max_global=0,max_pipe_sum_abs=0,max_junction_rate=0;

    long double inventory(const State& s) const {
        long double sum=0;
        for(std::size_t j=0;j<s.pressure.size();++j)
            sum+=(j==0||j+1==s.pressure.size()?.5L:1.L)*s.pressure[j];
        return s.area*s.dx/b2*sum;
    }
    double source(std::size_t k,double p,double M) const {
        const auto& pipe=n.pipes[k];
        const double coefficient=pipe.friction*b2/(2*pipe.diameter*old[k].area);
        return coefficient*M*std::abs(M)/p;
    }
    struct Closure {long double external=0,junction=0,absolute_junction=0;double max_junction=0;};
    Closure closure(const std::vector<State>& states,const std::vector<CompressorState>& comp,double t) const {
        std::vector<long double> out(n.nodes.size());
        for(std::size_t k=0;k<states.size();++k) {
            out[node.at(n.pipes[k].start)]+=states[k].mass_flow.front();
            out[node.at(n.pipes[k].end)]-=states[k].mass_flow.back();
        }
        for(std::size_t k=0;k<comp.size();++k) {
            out[node.at(n.compressors[k].start)]+=comp[k].mass_flow;
            out[node.at(n.compressors[k].end)]-=comp[k].mass_flow;
        }
        Closure r;
        for(std::size_t i=0;i<n.nodes.size();++i) {
            if(n.nodes[i].kind==v50::gas::Kind::Pressure) r.external+=out[i];
            else {
                const double withdrawal=n.nodes[i].boundary.at(t);
                const long double e=out[i]+withdrawal;
                r.external-=withdrawal;r.junction+=e;r.absolute_junction+=std::abs(e);
                r.max_junction=std::max(r.max_junction,double(std::abs(e)));
            }
        }
        return r;
    }
    void fields(const char* name,const std::vector<State>& states) {
        std::ofstream f(dir/name);f<<std::setprecision(17)<<"pipe,index,dx_m,area_m2,p_pa,M_kg_s\n";
        for(const auto& s:states)for(std::size_t j=0;j<s.pressure.size();++j)
            f<<s.id<<','<<j<<','<<s.dx<<','<<s.area<<','<<s.pressure[j]<<','<<s.mass_flow[j]<<'\n';
    }
public:
    PublicMassAudit(const Solver& s,const std::filesystem::path& output):n(s.network()),old(s.state()),old_comp(s.compressor_state()),acc(old.size()),dir(output) {
        std::filesystem::create_directories(dir);
        b2=n.options.gas_constant*n.options.temperature/n.options.molar_mass;
        for(std::size_t i=0;i<n.nodes.size();++i)node[n.nodes[i].id]=i;
        pipes.open(dir/"pipe_history.csv");global.open(dir/"global_history.csv");compressors.open(dir/"compressor_history.csv");
        pipes<<std::setprecision(17)<<"step,time_s,dt_s,pipe,mass_kg,mass_increment_kg,boundary_increment_kg,residual_kg,cumulative_residual_kg,source_correction_kg,cumulative_source_kg,throughput_increment_kg,cumulative_throughput_kg,old_ML,old_MR,new_ML,new_MR,old_pL,old_pR,new_pL,new_pR,max_cell_rate_kg_m3_s,max_density_rate_kg_m3_s\n";
        global<<std::setprecision(17)<<"step,time_s,dt_s,pipe_residual_sum_kg,solver_global_residual_kg,junction_increment_kg,junction_abs_increment_kg,closure_error_kg,cumulative_pipe_kg,cumulative_global_kg,cumulative_junction_kg,pipe_abs_cumulative_sum_kg,source_sum_kg,solver_source_sum_kg,external_old_kg_s,external_new_kg_s,junction_old_kg_s,junction_new_kg_s,max_junction_rate_kg_s,solver_inventory_kg,pipe_inventory_sum_kg\n";
        compressors<<std::setprecision(17)<<"step,time_s,compressor,old_M,new_M\n";
        for(std::size_t k=0;k<old.size();++k) {
            auto& a=acc[k];a.mass0=a.mass=a.min_mass=a.max_mass=inventory(old[k]);mass0+=a.mass0;
        }
        fields("initial_fields.csv",old);
    }
    void observe(const Solver& s) {
        const auto& d=s.diagnostics();if(!d.steps)return;
        const double dt=d.dt;const auto before=closure(old,old_comp,old_time),after=closure(s.state(),s.compressor_state(),d.time);
        long double pipe_sum=0,source_sum=0,abs_cumulative=0,mass_sum=0;
        for(std::size_t k=0;k<old.size();++k) {
            const auto& a=old[k];const auto& b=s.state()[k];auto& z=acc[k];
            long double dm=0,cell_sum=0;double cell_rate=0,density_rate=0;
            for(std::size_t j=0;j<a.pressure.size();++j) {
                const long double drho=(static_cast<long double>(b.pressure[j])-a.pressure[j])/b2;
                dm+=a.area*a.dx*(j==0||j+1==a.pressure.size()?.5L:1.L)*drho;
                density_rate=std::max(density_rate,double(std::abs(drho)/dt));
                if(j+1<a.pressure.size()) {
                    const long double drho_r=(static_cast<long double>(b.pressure[j+1])-a.pressure[j+1])/b2;
                    const long double flux=.5L*dt*(static_cast<long double>(a.mass_flow[j])+b.mass_flow[j]-a.mass_flow[j+1]-b.mass_flow[j+1]);
                    const long double r=.5L*a.area*a.dx*(drho+drho_r)-flux;
                    cell_sum+=r;cell_rate=std::max(cell_rate,double(std::abs(r)/(a.area*a.dx*dt)));
                }
            }
            const long double flux=.5L*dt*(static_cast<long double>(a.mass_flow.front())+b.mass_flow.front()-a.mass_flow.back()-b.mass_flow.back());
            const long double r=dm-flux;
            const double ds=(source(k,b.pressure.back(),b.mass_flow.back())-source(k,b.pressure.front(),b.mass_flow.front()))-(source(k,a.pressure.back(),a.mass_flow.back())-source(k,a.pressure.front(),a.mass_flow.front()));
            const long double correction=-.25L*dt*dt*ds;
            const long double throughput=.25L*dt*(std::abs(a.mass_flow.front())+std::abs(b.mass_flow.front())+std::abs(a.mass_flow.back())+std::abs(b.mass_flow.back()));
            z.mass+=dm;z.min_mass=std::min(z.min_mass,z.mass);z.max_mass=std::max(z.max_mass,z.mass);z.residual+=r;z.source+=correction;z.throughput+=throughput;
            if(std::abs(z.residual)>z.max_residual){z.max_residual=double(std::abs(z.residual));z.max_residual_time=d.time;}
            z.max_cell_rate=std::max(z.max_cell_rate,cell_rate);z.max_density_rate=std::max(z.max_density_rate,density_rate);
            max_telescoping=std::max(max_telescoping,double(std::abs(r-cell_sum)));
            pipe_sum+=r;source_sum+=correction;abs_cumulative+=std::abs(z.residual);mass_sum+=z.mass;
            pipes<<d.steps<<','<<d.time<<','<<dt<<','<<b.id<<','<<z.mass<<','<<dm<<','<<flux<<','<<r<<','<<z.residual<<','<<correction<<','<<z.source<<','<<throughput<<','<<z.throughput<<','<<a.mass_flow.front()<<','<<a.mass_flow.back()<<','<<b.mass_flow.front()<<','<<b.mass_flow.back()<<','<<a.pressure.front()<<','<<a.pressure.back()<<','<<b.pressure.front()<<','<<b.pressure.back()<<','<<cell_rate<<','<<density_rate<<'\n';
        }
        const long double jinc=.5L*dt*(before.junction+after.junction),jabs=.5L*dt*(before.absolute_junction+after.absolute_junction);
        const long double err=static_cast<long double>(d.physical_mass_residual)-pipe_sum-jinc;
        cumulative_pipe+=pipe_sum;cumulative_global+=d.physical_mass_residual;cumulative_junction+=jinc;cumulative_junction_abs+=jabs;cumulative_source+=source_sum;
        max_global=std::max(max_global,double(std::abs(cumulative_global)));max_pipe_sum_abs=std::max(max_pipe_sum_abs,double(abs_cumulative));
        max_global_crosscheck=std::max(max_global_crosscheck,double(std::abs(err)));max_source_crosscheck=std::max(max_source_crosscheck,double(std::abs(source_sum-d.crossed_source_correction)));
        max_junction_rate=std::max({max_junction_rate,before.max_junction,after.max_junction});
        global<<d.steps<<','<<d.time<<','<<dt<<','<<pipe_sum<<','<<d.physical_mass_residual<<','<<jinc<<','<<jabs<<','<<err<<','<<cumulative_pipe<<','<<cumulative_global<<','<<cumulative_junction<<','<<abs_cumulative<<','<<source_sum<<','<<d.crossed_source_correction<<','<<before.external<<','<<after.external<<','<<before.junction<<','<<after.junction<<','<<std::max(before.max_junction,after.max_junction)<<','<<d.gas_mass<<','<<mass_sum<<'\n';
        for(std::size_t k=0;k<old_comp.size();++k)compressors<<d.steps<<','<<d.time<<','<<old_comp[k].id<<','<<old_comp[k].mass_flow<<','<<s.compressor_state()[k].mass_flow<<'\n';
        old=s.state();old_comp=s.compressor_state();old_time=d.time;
    }
    void finish(const Solver& s) {
        fields("final_fields.csv",s.state());
        std::ofstream f(dir/"pipe_summary.csv");f<<std::setprecision(17)<<"pipe,initial_mass_kg,final_mass_kg,min_mass_kg,max_mass_kg,inventory_excursion_kg,cumulative_residual_kg,max_abs_cumulative_residual_kg,time_of_max_s,max_initial_pct,max_excursion_pct,throughput_mean_end_kg,max_throughput_pct,cumulative_source_kg,max_cell_rate_kg_m3_s,max_density_rate_kg_m3_s,local_rate_ratio_pct\n";
        for(std::size_t k=0;k<acc.size();++k) {
            const auto& a=acc[k];const long double excursion=a.max_mass-a.min_mass;
            f<<old[k].id<<','<<a.mass0<<','<<a.mass<<','<<a.min_mass<<','<<a.max_mass<<','<<excursion<<','<<a.residual<<','<<a.max_residual<<','<<a.max_residual_time<<','<<100*a.max_residual/a.mass0<<','<<(excursion>0?100*a.max_residual/excursion:std::numeric_limits<long double>::quiet_NaN())<<','<<a.throughput<<','<<(a.throughput>0?100*a.max_residual/a.throughput:std::numeric_limits<long double>::quiet_NaN())<<','<<a.source<<','<<a.max_cell_rate<<','<<a.max_density_rate<<','<<(a.max_density_rate>0?100*a.max_cell_rate/a.max_density_rate:std::numeric_limits<double>::quiet_NaN())<<'\n';
        }
        std::ofstream q(dir/"audit_check.json");q<<std::setprecision(17)<<"{\n\"initial_mass_kg\":"<<mass0<<",\n\"max_global_cumulative_kg\":"<<max_global<<",\n\"global_initial_pct\":"<<100*max_global/mass0<<",\n\"max_pipe_abs_cumulative_sum_kg\":"<<max_pipe_sum_abs<<",\n\"final_global_kg\":"<<cumulative_global<<",\n\"final_pipe_sum_kg\":"<<cumulative_pipe<<",\n\"final_junction_integral_kg\":"<<cumulative_junction<<",\n\"junction_absolute_integral_kg\":"<<cumulative_junction_abs<<",\n\"max_junction_balance_kg_s\":"<<max_junction_rate<<",\n\"max_global_step_closure_error_kg\":"<<max_global_crosscheck<<",\n\"max_source_step_crosscheck_kg\":"<<max_source_crosscheck<<",\n\"max_cell_pipe_telescoping_error_kg\":"<<max_telescoping<<",\n\"final_source_sum_kg\":"<<cumulative_source<<",\n\"last_step_s\":"<<s.diagnostics().dt<<",\n\"steps\":"<<s.diagnostics().steps<<"\n}\n";
    }
};
