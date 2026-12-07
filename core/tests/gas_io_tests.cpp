#include "v50/gas_io.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <functional>
#include <array>
#include <sstream>
#include <vector>
#include <cmath>
using namespace v50::gas;
int main(){
    const auto root=std::filesystem::temp_directory_path()/("v50-gas-io-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));int checks=0;
    auto write=[&](const std::string& file,const std::string& text){std::ofstream f(root/file);f<<text;};
    auto expect=[&](bool value,const std::string& msg){++checks;if(!value)throw std::runtime_error(msg);};
    auto rejects=[&](const std::function<void()>& fn){bool rejected=false;try{fn();}catch(const std::exception&){rejected=true;}expect(rejected,"invalid input accepted");};
    std::filesystem::create_directories(root);
    const std::string cfg="model=ideal_isothermal\nfluid=natural_gas\ntemperature_k=300\nmolar_mass_kg_mol=0.018\ndt_s=0.01\nduration_s=0.05\n";
    const std::string boundaries="time_s,node_id,value\n0,\"s,1\",5000000\n0.05,\"s,1\",5000000\n0,t,1\n0.05,t,1\n";
    try{
        write("fluid.cfg",cfg);write("nodes.csv","node_id,kind,initial_pressure_pa\n\"s,1\",pressure,5000000\nt,demand,5000000\n");write("pipes.csv","pipe_id,start_node,end_node,length_m,diameter_m,friction_factor,initial_mass_flow_kg_s,reaches\np,\"s,1\",t,100,0.5,0,1,4\n");write("boundaries.csv",boundaries);
        auto c=read_case(root);expect(c.network.nodes[0].id=="s,1","quoted CSV ID");expect(c.network.nodes[1].boundary.at(.025)==1,"boundary interpolation");
        expect(!c.network.options.include_gravity&&c.network.options.gravity==9.81&&c.network.nodes[0].elevation==0,"legacy gravity defaults");
        expect(c.network.options.absolute_tolerance==1e-9&&c.network.options.relative_tolerance==1e-10&&c.network.options.max_iterations==60,"legacy nonlinear defaults preserved");
        write("fluid.cfg",cfg+"nonlinear_absolute_tolerance_kg_s=1e-10\nnonlinear_relative_tolerance=1e-12\nnonlinear_max_iterations=60\n");
        auto strict=read_case(root);
        expect(strict.network.options.absolute_tolerance==1e-10&&strict.network.options.relative_tolerance==1e-12&&strict.network.options.max_iterations==60,"explicit common verification tolerances wired");
        for(const auto& bad:{"nonlinear_absolute_tolerance_kg_s=0\n","nonlinear_relative_tolerance=-1\n","nonlinear_relative_tolerance=nan\n","nonlinear_max_iterations=0\n","nonlinear_max_iterations=1.5\n","nonlinear_max_iterations=1001\n"}) {write("fluid.cfg",cfg+bad);rejects([&]{read_case(root);});}
        write("fluid.cfg",cfg);
        expect(run_case(root,root/"result")==0,"valid run");expect(std::filesystem::exists(root/"result"/"input"/"nodes.csv"),"input snapshot");rejects([&]{run_case(root,root/"result");});
        std::ifstream metadata(root/"result"/"run.json");std::string text((std::istreambuf_iterator<char>(metadata)),{});expect(text.find("\"completed\"")!=text.npos&&text.find("\"field_validated\": false")!=text.npos,"honest result status");
        expect(text.find("cumulative maxima through each accepted step")!=text.npos,"residual history semantics in metadata");
        expect(text.find("\"nonlinear_scaled_infinity_cutoff\": 0.05")!=text.npos&&text.find("\"nonlinear_max_backtracks\": 40")!=text.npos,"Newton stopping contract recorded");
        std::ifstream diagnostics(root/"result"/"diagnostics.csv");std::string row;std::getline(diagnostics,row);
        expect(row.find("max_characteristic_residual_kg_s,max_junction_residual_kg_s,max_pressure_boundary_residual_pa")!=row.npos,"cumulative residual CSV names");
        std::array<double,3> previous{};bool monotone=true;std::size_t count=0;
        while(std::getline(diagnostics,row)){std::istringstream stream(row);std::string field;std::size_t col=0;while(std::getline(stream,field,',')){if(col>=9&&col<=11){const auto index=col-9;const double current=std::stod(field);monotone=monotone&&current>=previous[index];previous[index]=current;}++col;}expect(col==16,"diagnostic field count");++count;}
        expect(count==6&&monotone,"every-step cumulative residual maxima are nondecreasing");
        write("fluid.cfg",cfg+"mystery=2\n");rejects([&]{read_case(root);});write("fluid.cfg",cfg+"dt_s=1\n");rejects([&]{read_case(root);});write("fluid.cfg",cfg+"max_mach=nan\n");rejects([&]{read_case(root);});write("fluid.cfg",cfg);
        write("boundaries.csv",boundaries+"0.05,t,1\n");rejects([&]{read_case(root);});write("boundaries.csv",boundaries+"0.04,unknown,1\n");rejects([&]{read_case(root);});write("boundaries.csv",boundaries);
        write("initial_profiles.csv","pipe_id,grid_index,pressure_pa\np,0,5000000\np,2,5000000\n");rejects([&]{read_case(root);});std::filesystem::remove(root/"initial_profiles.csv");
        write("fluid.cfg","model=gerg\nfluid=natural_gas\ntemperature_k=300\nmolar_mass_kg_mol=0.018\ndt_s=0.01\nduration_s=0.05\n");rejects([&]{read_case(root);});
        // Material tables, exact metadata, friction closure and sparse field output.
        const std::string real_cfg="model=tabulated_isothermal\nfluid=natural_gas\ntemperature_k=300\nmolar_mass_kg_mol=0.018\ndt_s=0.01\nduration_s=0.05\n"
            "eos_table=density.csv\neos_identifier=synthetic nonlinear density\neos_provider=analytic test\neos_provenance=local fixture, not HEOS\neos_composition=fixed test mixture\n"
            "field_output_interval_s=0.03\nnode_output_interval_s=0.03\n";
        const std::string density="pressure_pa,density_kg_m3\n4000000,20\n5000000,30\n7000000,55\n";
        const std::string friction_header="pipe_id,model,roughness_m,dynamic_viscosity_pa_s,efficiency\n";
        write("fluid.cfg",real_cfg);write("density.csv",density);
        write("pipe_friction.csv",friction_header+"p,colebrook,0.000005,0.000011,1.1\n");
        c=read_case(root);expect(c.model=="tabulated_isothermal"&&bool(c.network.eos),"tabulated model wired");
        expect(c.network.eos->metadata().identifier=="synthetic nonlinear density"&&c.network.eos->metadata().provider=="analytic test"&&
            c.network.eos->metadata().provenance=="local fixture, not HEOS"&&c.network.eos->metadata().composition=="fixed test mixture","EOS provenance preserved");
        expect(c.network.eos->pressure_min()==4e6&&c.network.eos->pressure_max()==7e6,"EOS pressure range");
        expect(c.network.pipes[0].friction_model==FrictionModel::Colebrook&&c.network.pipes[0].efficiency==1.1&&
            c.network.pipes[0].roughness==5e-6&&c.network.pipes[0].dynamic_viscosity==1.1e-5,"Colebrook metadata wired");
        expect(run_case(root,root/"real_output")==0,"real EOS run");
        auto read_text=[&](const std::filesystem::path& file){std::ifstream f(file);return std::string((std::istreambuf_iterator<char>(f)),{});};
        expect(read_text(root/"real_output"/"input"/"density.csv")==density,"EOS snapshot bytes preserved");
        expect(read_text(root/"real_output"/"input"/"pipe_friction.csv")==friction_header+"p,colebrook,0.000005,0.000011,1.1\n","friction snapshot bytes preserved");
        auto times=[&](const std::filesystem::path& file){std::ifstream f(file);std::string line;std::getline(f,line);std::vector<double> out;while(std::getline(f,line)){double t=std::stod(line.substr(0,line.find(',')));if(out.empty()||out.back()!=t)out.push_back(t);}return out;};
        for(const auto& file:{"nodes.csv","fields.csv"}) {auto t=times(root/"real_output"/file);expect(t.size()==3,"sparse output times count");expect(std::abs(t[0])<1e-14&&std::abs(t[1]-.03)<1e-14&&std::abs(t[2]-.05)<1e-14,"initial cadence and final output");}
        expect(times(root/"real_output"/"diagnostics.csv").size()==6,"diagnostics retained for all five steps plus initial");
        const auto real_meta=read_text(root/"real_output"/"run.json");expect(real_meta.find("tabulated_isothermal_prc")!=real_meta.npos&&real_meta.find("local fixture, not HEOS")!=real_meta.npos,"real model metadata");
        expect(real_meta.find("not a conservation fix")!=real_meta.npos,"physical mass defect disclosed");
        expect(read_text(root/"real_output"/"initial_state_audit.json").find("\"state_modified\": false")!=std::string::npos,"read-only initial audit emitted");
        // Elevations are an opt-in sidecar, not a changed legacy node header.
        write("fluid.cfg",real_cfg+"include_gravity=yes\n");rejects([&]{read_case(root);});
        write("fluid.cfg",real_cfg+"include_gravity=true\n");rejects([&]{read_case(root);});
        const std::string elevation="node_id,elevation_m\n\"s,1\",12\nt,22\n";
        write("node_elevations.csv","node_id,elevation_m\n\"s,1\",12\n");rejects([&]{read_case(root);});
        write("node_elevations.csv",elevation+"t,22\n");rejects([&]{read_case(root);});
        write("node_elevations.csv",elevation+"unknown,0\n");rejects([&]{read_case(root);});
        write("node_elevations.csv","node_id,elevation_m\n\"s,1\",nan\nt,22\n");rejects([&]{read_case(root);});
        write("node_elevations.csv",elevation);write("fluid.cfg",real_cfg+"include_gravity=true\ngravity_m_s2=0\n");rejects([&]{read_case(root);});
        write("fluid.cfg",real_cfg+"include_gravity=true\ngravity_m_s2=9.807\n");
        c=read_case(root);expect(c.network.options.include_gravity&&c.network.options.gravity==9.807&&c.network.nodes[1].elevation==22,"gravity sidecar wired");
        expect(run_case(root,root/"inclined")==0,"gravity IO run");
        expect(read_text(root/"inclined"/"input"/"node_elevations.csv")==elevation,"elevation bytes preserved");
        expect(read_text(root/"inclined"/"run.json").find("\"include_gravity\": true")!=std::string::npos,"enabled gravity recorded");
        write("fluid.cfg",real_cfg+"include_gravity=false\n");expect(!read_case(root).network.options.include_gravity,"elevation retained without implicit gravity activation");
        std::filesystem::remove(root/"node_elevations.csv");
        auto altered=[&](std::string a,const std::string& before,const std::string& after){const auto pos=a.find(before);expect(pos!=a.npos,"test replacement exists");a.replace(pos,before.size(),after);return a;};
        for(const auto& path:{"../density.csv","/tmp/density.csv","nested/density.csv","..","."}) {write("fluid.cfg",altered(real_cfg,"eos_table=density.csv",std::string("eos_table=")+path));rejects([&]{read_case(root);});}
        write("fluid.cfg",altered(real_cfg,"eos_provider=analytic test\n",""));rejects([&]{read_case(root);});
        write("fluid.cfg",cfg+"eos_table=density.csv\n");rejects([&]{read_case(root);});
        write("fluid.cfg",altered(real_cfg,"field_output_interval_s=0.03","field_output_interval_s=-0.03"));rejects([&]{read_case(root);});
        write("fluid.cfg",real_cfg);write("density.csv","p,rho\n4000000,20\n7000000,55\n");rejects([&]{read_case(root);});
        write("density.csv","pressure_pa,density_kg_m3\n4000000,20\n4000000,30\n");rejects([&]{read_case(root);});
        write("density.csv",density);
        write("pipe_friction.csv",friction_header+"p,colebrook,0.000005,0.000011,1\np,colebrook,0.000005,0.000011,1\n");rejects([&]{read_case(root);});
        write("pipe_friction.csv",friction_header+"unknown,colebrook,0.000005,0.000011,1\n");rejects([&]{read_case(root);});
        for(const auto& entry:{"p,fixed,0.000005,0.000011,1\n","p,fixed,0,0.000011,1.1\n","p,colebrook,0,0,1\n","p,colebrook,0,0.000011,0\n","p,unknown,0,0.000011,1\n"}) {write("pipe_friction.csv",friction_header+entry);rejects([&]{read_case(root);});}
        write("pipe_friction.csv",friction_header+"p,fixed,0,0.000011,1\n");expect(read_case(root).network.pipes[0].friction_model==FrictionModel::Fixed,"explicit fixed friction contract");
        write("boundaries.csv",altered(boundaries,"0.05,\"s,1\",5000000","0.05,\"s,1\",8000000"));rejects([&]{Solver out_of_range(read_case(root).network);});write("boundaries.csv",boundaries);
        std::filesystem::remove(root/"pipe_friction.csv");std::filesystem::remove(root/"density.csv");
        write("fluid.cfg",cfg+"universal_gas_constant_j_mol_k=8.314\n");
        write("nodes.csv","node_id,kind,initial_pressure_pa\ns,pressure,5000000\nc,demand,6000000\nt,demand,6000000\n");
        write("pipes.csv","pipe_id,start_node,end_node,length_m,diameter_m,friction_factor,initial_mass_flow_kg_s,reaches\np,c,t,100,0.5,0,1,4\n");
        write("boundaries.csv","time_s,node_id,value\n0,s,5000000\n0.05,s,5000000\n0,c,0\n0.05,c,0\n0,t,1\n0.05,t,1\n");
        const std::string comps="compressor_id,start_node,end_node,initial_mass_flow_kg_s,allow_reverse_flow\nboost,s,c,1,false\n";
        const std::string ratios="time_s,compressor_id,pressure_ratio\n0,boost,1.2\n0.05,boost,1.2\n";
        write("compressors.csv",comps);rejects([&]{read_case(root);});write("compressor_ratios.csv",ratios);
        expect(read_case(root).network.options.gas_constant==8.314,"reference gas constant preserved");
        expect(run_case(root,root/"compressed")==0,"compressor-only supply output");
        std::ifstream cf(root/"compressed"/"compressors.csv");std::getline(cf,row);expect(row.find("mass_flow_kg_s,pressure_ratio,inlet_pressure_pa,outlet_pressure_pa")!=row.npos,"compressor output units");
        expect(std::filesystem::exists(root/"compressed"/"input"/"compressor_ratios.csv"),"compressor input snapshot");
        write("compressor_ratios.csv",ratios+"0.05,boost,1.2\n");rejects([&]{read_case(root);});
        write("compressor_ratios.csv","time_s,compressor_id,pressure_ratio\n0,missing,1.2\n");rejects([&]{read_case(root);});write("compressor_ratios.csv",ratios);
        write("compressors.csv","compressor_id,start_node,end_node,initial_mass_flow_kg_s,allow_reverse_flow\nboost,s,c,1,yes\n");rejects([&]{read_case(root);});
        std::filesystem::remove_all(root);std::cout<<"Gas IO: "<<checks<<" checks passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<"Gas IO: "<<e.what()<<" (fixture "<<root<<")\n";std::filesystem::remove_all(root);return 1;}
}
