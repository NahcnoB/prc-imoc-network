#include "v50/epanet.hpp"
#include <array>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace fs=std::filesystem;
namespace {
int assertions=0;
void check(bool ok,const std::string& what) {++assertions;if(!ok) throw std::runtime_error(what);}
void close(double a,double b,double tolerance,const std::string& what) {
    std::ostringstream why;why<<std::setprecision(17)<<what<<": "<<a<<" != "<<b;
    check(std::isfinite(a)&&std::abs(a-b)<=tolerance,why.str());
}
void put(const fs::path& path,const std::string& text) {std::ofstream out(path);out<<text;check(bool(out),"fixture write");}
std::string get(const fs::path& path) {std::ifstream in(path);return {std::istreambuf_iterator<char>(in),{}};}
std::string replace(std::string text,const std::string& from,const std::string& to) {
    const auto at=text.find(from);check(at!=std::string::npos,"fixture replacement not found: "+from);text.replace(at,from.size(),to);return text;
}
template<class F> void rejects(F action,const std::string& wanted) {
    try {action();} catch(const std::exception& e) {check(std::string(e.what()).find(wanted)!=std::string::npos,"wrong rejection: "+std::string(e.what()));return;}
    throw std::runtime_error("expected rejection: "+wanted);
}
std::string fixture(const std::string& units="LPS",double q_scale=.001,bool us=false) {
    const double scale=us?.3048:1;
    std::ostringstream out;out<<std::setprecision(17)
        <<"[TITLE]\nOfficial EPANET snapshot import regression\n[JUNCTIONS]\n"
        <<"J_alpha "<<5/scale<<' '<<.02/q_scale<<"\n"
        <<"9001 "<<10/scale<<' '<<.01/q_scale<<"\n"
        <<"[RESERVOIRS]\nR_source "<<400/scale<<"\n[PIPES]\n"
        <<"P_main R_source J_alpha "<<1000/scale<<' '<<.25/(us?.0254:.001)<<' '<<.0001*1000/scale<<" 0 OPEN\n"
        <<"0042 J_alpha 9001 "<<500/scale<<' '<<.15/(us?.0254:.001)<<' '<<.0001*1000/scale<<" 0 OPEN\n"
        <<"[OPTIONS]\nUNITS "<<units<<"\nHEADLOSS D-W\nACCURACY 0.00000001\nTRIALS 100\n"
        <<"[TIMES]\nDURATION 0\n[REPORT]\nSTATUS YES\n[END]\n";
    return out.str();
}
}
int main(int argc,char** argv) {
    const auto dir=fs::temp_directory_path()/("v50_epanet_test_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        fs::create_directories(dir);const auto inp=dir/"network.inp";
        v50::EpanetImportOptions options;options.wave_speed=1000;if(argc>1) options.toolkit_library=argv[1];
        const auto original=fixture();put(inp,original);
        v50::EpanetImportResult si;
        try {si=v50::read_epanet(inp,options);} catch(const std::exception& e) {
            if(argc==1&&!std::getenv("V50_EPANET_LIBRARY")&&std::string(e.what()).find("cannot load the official")!=std::string::npos) {
                std::cout<<"SKIP: optional official EPANET toolkit unavailable; run tools/bootstrap_epanet.sh and set V50_EPANET_LIBRARY\n";fs::remove_all(dir);return 77;
            }
            throw;
        }
        check(si.toolkit_version==20200,"pinned 2.2 version");check(si.node_ids.size()==3&&si.pipe_ids.size()==2,"component counts");
        check(si.node_ids[0].original_id=="J_alpha"&&si.node_ids[1].original_id=="9001"&&si.node_ids[2].original_id=="R_source","EPANET node ID order");
        check(si.node_ids[1].internal_id==2&&si.pipe_ids[1].original_id=="0042"&&si.pipe_ids[1].internal_id==2,"IDs are not parsed as integers");
        check(si.network.pipes[0].start_node==3&&si.network.pipes[0].end_node==1,"toolkit endpoint mapping");
        close(si.network.pipes[0].length,1000,1e-10,"SI length");close(si.network.pipes[0].diameter,.25,1e-14,"SI diameter");
        close(si.network.pipes[0].roughness,.0001,1e-16,"SI roughness mm to m");
        close(si.network.pipes[0].initial_flow,.03,2e-10,"demand-determined main flow");close(si.network.pipes[1].initial_flow,.01,2e-10,"branch flow");
        close(si.network.nodes[2].reservoir_head,400,1e-10,"reservoir head");close(si.network.nodes[2].elevation,0,0,"reservoir port elevation not inferred from head");
        close(si.node_heads_m[0],si.network.pipes[0].initial_head_end,0,"original EPANET head retained");
        close(si.node_demands_m3s[2],-.03,2e-10,"toolkit reservoir supply retained");
        check(si.network.options.friction==v50::Friction::Fixed&&si.network.options.cavitation==v50::Cavitation::None,"explicit snapshot friction and no default cavitation");
        check(si.max_junction_balance_m3s<1e-9,"EPANET junction balance");check(si.source_fingerprint.substr(0,8)=="fnv1a64:","provenance fingerprint named accurately");
        const std::array<const char*,10> names{{"CFS","GPM","MGD","IMGD","AFD","LPS","LPM","MLD","CMH","CMD"}};
        const std::array<double,10> factors{{.028316846592,.003785411784/60,.003785411784*1e6/86400,.00454609*1e6/86400,1233.48183754752/86400,.001,.001/60,1000./86400,1./3600,1./86400}};
        for(std::size_t i=0;i<names.size();++i) {
            put(inp,fixture(names[i],factors[i],i<5));const auto converted=v50::read_epanet(inp,options);
            const auto& p=converted.network.pipes[0];close(p.initial_flow,.03,2e-10,std::string(names[i])+" flow conversion");
            close(p.length,1000,2e-10,"length conversion");close(p.diameter,.25,2e-14,"diameter conversion");close(p.roughness,.0001,1e-16,"roughness conversion");
            // EPANET's own internal unit constants are rounded; do not demand bitwise SI/US agreement.
            close(p.initial_head_end,si.network.pipes[0].initial_head_end,.001,"same physical hydraulic snapshot across units");
        }
        put(inp,replace(original,"P_main R_source J_alpha","P_main J_alpha R_source"));
        const auto reverse=v50::read_epanet(inp,options);close(reverse.network.pipes[0].initial_flow,-.03,2e-10,"negative link orientation preserved");
        close(reverse.network.pipes[0].friction_flag,si.network.pipes[0].friction_flag,1e-10,"reverse orientation Darcy calibration");
        auto hw=replace(original,"HEADLOSS D-W","HEADLOSS H-W");hw=replace(hw,"250 0.10000000000000001","250 120");hw=replace(hw,"150 0.10000000000000001","150 120");
        put(inp,hw);rejects([&]{v50::read_epanet(inp,options);},"Hazen-Williams requires explicit");
        auto allowed=options;allowed.allow_hazen_williams_fixed_darcy=true;const auto hws=v50::read_epanet(inp,allowed);
        for(const auto& p:hws.network.pipes) {
            const double u=p.initial_flow/p.area();close(p.friction_flag*p.length*u*std::abs(u)/(2*hws.network.options.gravity*p.diameter),p.initial_head_start-p.initial_head_end,1e-12,"H-W initial loss exactly calibrated");
            close(p.hw_coefficient,120,0,"H-W coefficient retained");close(p.roughness,0,0,"H-W C never interpreted as roughness");
        }
        // All demand categories, default pattern, multiplier and pattern-start offset belong to EPANET.
        auto patterned=replace(original,"[OPTIONS]","[DEMANDS]\nJ_alpha 20 P_var domestic\nJ_alpha 5 P_const industrial\n[PATTERNS]\nP_var 1 2 3\nP_const 2 2 2\n[OPTIONS]");
        patterned=replace(patterned,"TRIALS 100","TRIALS 100\nDEMAND MULTIPLIER 1.5\nPATTERN P_var");
        patterned=replace(patterned,"DURATION 0","DURATION 0\nPATTERN TIMESTEP 1:00\nPATTERN START 1:00");
        put(inp,patterned);rejects([&]{v50::read_epanet(inp,options);},"varies with time");
        auto freeze=options;freeze.freeze_patterns_at_start=true;const auto patterned_result=v50::read_epanet(inp,freeze);
        close(patterned_result.network.nodes[0].demand,.075,1e-12,"multiple categories with pattern start and multiplier");
        close(patterned_result.network.nodes[1].demand,.03,1e-12,"default demand pattern applied by toolkit");
        auto constant=replace(original,"[OPTIONS]","[PATTERNS]\nP_const 2 2 2\n[OPTIONS]");constant=replace(constant,"TRIALS 100","TRIALS 100\nPATTERN P_const");
        put(inp,constant);close(v50::read_epanet(inp,options).network.nodes[0].demand,.04,1e-12,"constant default pattern allowed without freezing");
        auto reservoir_pattern=replace(original,"R_source 400\n","R_source 400 P_head\n");
        reservoir_pattern=replace(reservoir_pattern,"[OPTIONS]","[PATTERNS]\nP_head 1 1.25\n[OPTIONS]");
        reservoir_pattern=replace(reservoir_pattern,"DURATION 0","DURATION 0\nPATTERN TIMESTEP 1:00\nPATTERN START 1:00");
        put(inp,reservoir_pattern);rejects([&]{v50::read_epanet(inp,options);},"varies with time");
        close(v50::read_epanet(inp,freeze).network.nodes[2].reservoir_head,500,1e-10,"toolkit reservoir head pattern and start offset");
        auto viscosity=replace(original,"TRIALS 100","TRIALS 100\nVISCOSITY 1.5\nSPECIFIC GRAVITY 1.02");
        put(inp,viscosity);const auto fluid=v50::read_epanet(inp,options);
        close(fluid.network.options.viscosity,1.5*1.1e-5*.3048*.3048,1e-18,"EPANET viscosity baseline preserved");
        close(fluid.network.options.density,1020,1e-10,"specific gravity with declared density reference");
        const std::array<std::pair<std::string,std::string>,10> bad{{
            {replace(original,"0 OPEN","0 CV"),"not an ordinary pipe"},
            {replace(original,"0 OPEN","0 CLOSED"),"closed pipe"},
            {replace(original,"0 OPEN","2 OPEN"),"minor-loss"},
            {replace(original,"[OPTIONS]","[EMITTERS]\nJ_alpha .1\n[OPTIONS]"),"emitter"},
            {replace(original,"[OPTIONS]","[CONTROLS]\nLINK P_main CLOSED AT TIME 1\n[OPTIONS]"),"controls"},
            {replace(original,"[OPTIONS]","[RULES]\nRULE one\nIF SYSTEM TIME > 1\nTHEN LINK P_main STATUS IS CLOSED\n[OPTIONS]"),"controls"},
            {replace(original,"TRIALS 100","TRIALS 100\nDEMAND MODEL PDA\nMINIMUM PRESSURE 0\nREQUIRED PRESSURE 20"),"PDA unsupported"},
            {replace(original,"[OPTIONS]","[TANKS]\nT_storage 0 10 0 20 10 0\n[OPTIONS]"),"tank"},
            {replace(original,"[OPTIONS]","[PUMPS]\nPU R_source J_alpha POWER 1\n[OPTIONS]"),"not an ordinary pipe"},
            {replace(original,"[OPTIONS]","[VALVES]\nVV J_alpha 9001 100 TCV 1 0\n[OPTIONS]"),"not an ordinary pipe"}
        }};
        for(const auto& item:bad) {put(inp,item.first);rejects([&]{v50::read_epanet(inp,options);},item.second);}
        put(inp,original);auto missing_wave=options;missing_wave.wave_speed=0;rejects([&]{v50::read_epanet(inp,missing_wave);},"wave_speed must be explicitly");
        auto cm=replace(original,"HEADLOSS D-W","HEADLOSS C-M");put(inp,cm);rejects([&]{v50::read_epanet(inp,options);},"Chezy-Manning");
        auto stagnant=replace(original,"J_alpha 5 20","J_alpha 5 0");stagnant=replace(stagnant,"9001 10 10","9001 10 0");
        put(inp,stagnant);rejects([&]{v50::read_epanet(inp,options);},"zero initial flow");
        put(inp,replace(original,"R_source 400","R_source 1"));rejects([&]{v50::read_epanet(inp,options);},"No hydraulic warning is accepted");
        // A known initial snapshot must stay in equilibrium when no transient event is requested.
        auto net=si.network;net.options.reaches=12;net.options.duration=.2;net.options.dt=.01;v50::Solver solver(net);const auto initial=solver.state();solver.run();
        for(std::size_t p=0;p<initial.size();++p) for(std::size_t j=0;j<initial[p].h.size();++j) {
            close(solver.state()[p].h[j],initial[p].h[j],2e-7,"EPANET snapshot equilibrium preserved in transient core");
            close(solver.state()[p].q_right[j],initial[p].q_right[j],1e-10,"EPANET snapshot flow preserved in transient core");
        }
        put(inp,original);si.write_metadata(dir/"metadata");check(get(inp)==original,"input bytes unchanged");
        check(get(dir/"metadata"/"epanet_ids.csv").find("pipe,2,\"0042\"")!=std::string::npos,"metadata original numeric-looking ID");
        check(get(dir/"metadata"/"epanet_metadata.txt").find("toolkit_version=20200")!=std::string::npos,"metadata toolkit version");
        check(get(dir/"metadata"/"epanet_initial_nodes.csv").find("\"R_source\",0,400")!=std::string::npos,"metadata reservoir head versus port elevation");
        check(fs::file_size(dir/"metadata"/"epanet_toolkit.rpt")>0,"official toolkit report retained");
        fs::remove_all(dir);std::cout<<"EPANET import tests: "<<assertions<<" checks passed using "<<si.toolkit_library<<'\n';return 0;
    } catch(const std::exception& e) {std::cerr<<"EPANET import test failure: "<<e.what()<<"\nFixtures retained at "<<dir<<'\n';return 1;}
}
