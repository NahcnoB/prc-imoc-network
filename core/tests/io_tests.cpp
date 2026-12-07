#include "v50/model.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace fs=std::filesystem;
namespace {
void check(bool ok,const char* message) {if(!ok) throw std::runtime_error(message);}
void close(double a,double b,const char* message) {check(std::abs(a-b)<1e-12,message);}
void put(const fs::path& p,const std::string& text) {fs::create_directories(p.parent_path());std::ofstream(p)<<text;}
std::string get(const fs::path& p) {std::ifstream in(p);return {std::istreambuf_iterator<char>(in),{}};}
template<class F> void throws(F f,const char* message) {try {f();}catch(const std::exception&){return;}throw std::runtime_error(message);}
void fixture(const fs::path& dir) {
    const auto in=dir/"input";
    put(in/"KNINPUT.DAT",
        "counts\r\n0 1 0 2 1 1\r\nconnections\r\n"
        "20 1 0\r\n101\r\n30 1 1\r\n303\r\n101\r\n40 0 1\r\n303\r\n"
        "pipe\r\n101 50 45 2D-1 100 100 120\r\n303 55 54 0.2 200 100 120\r\n"
        "hydraulics\r\n20 0 -0.2\r\n40 2 4\r\n30 1 12\r\n"
        "rated pump\r\n8 0.2 10\r\nflow units\r\n1\r\n");
    put(in/"INPUT.DAT","reaches duration interpolation vaporHead\n4 1 2 -10.4\n");
    // Deliberately reordered flex rows exercise external-ID mapping.
    put(in/"FLEX.DAT","pipe speed friction roughness thickness\n303 1100 -1 0.03 0.002\n101 1000 0.02 0.02 0.001\n");
    // The original files have inactive trailing notes. They are outside NL records.
    put(in/"leak.dat","1\npipe location value kind cd\n303 25 2 -1 0.6\n10 inactive note\n");
    put(in/"ppattern.dat","type check ramp rpm eta inertia speed\n2 1 0 1100 .84 16.85 1\n");
    put(in/"vpattern.dat","type time\n2 0.2\n");
    std::ostringstream valve;
    valve<<"valve curves\nclosure area\n";
    for(int i=0;i<21;++i) {for(int j=0;j<5;++j) valve<<i*5<<' '<<100-i*5<<' ';valve<<'\n';}
    put(in/"valvecurve.dat",valve.str());
    std::ostringstream curve;for(int i=0;i<72;++i) curve<<i*.01<<' ';
    const auto db=dir/"database"/"pump_specific_speed"/"0.46";
    put(db/"headcharcurve0.46.dat",curve.str());put(db/"torqcharcurve0.46.dat",curve.str());
    put(dir/"ioconv.TXT","303 2\n");
}
}

int main(int argc,char** argv) {
    const auto dir=fs::temp_directory_path()/("v50_io_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        fixture(dir); auto net=v50::read_legacy(dir);
        check(net.pipes.size()==2&&net.nodes.size()==3,"component count");
        check(net.pipes[0].start_node==20&&net.pipes[0].end_node==30,"pipe endpoint mapping");
        check(net.pipes[1].start_node==30&&net.pipes[1].end_node==40,"second pipe endpoints");
        close(net.pipes[0].diameter,.1,"diameter mm to m"); close(net.pipes[0].initial_flow,.2,"Fortran D exponent");
        close(net.pipes[1].roughness,.00003,"roughness conversion and sparse ID mapping");
        close(net.nodes[0].reservoir_head,50,"reservoir endpoint head, not demand");
        close(net.nodes[1].pump.suction_head,12,"hydraulic ID mapping/pump suction");
        close(net.nodes[2].valve.outlet_head,4,"hydraulic ID mapping/valve outlet");
        close(net.options.vapor_head,-10.4,"vapor head remains gauge");
        check(net.nodes[1].pump.head_curve.size()==72,"all pump curve samples retained");
        close(net.nodes[1].pump.head_curve.back(),.71,"last pump curve sample");
        close(net.leaks[0].area,v50::pi*1e-6,"leak diameter conversion");close(net.leaks[0].position,.25,"leak location percent");
        put(dir/"input"/"CPP_OPTIONS.DAT","friction=zielke\ncavitation=none\nnu=1D-6\nrho=1000\nvapor_head=-9.5\ndt=.001\nreaches=8\nduration=2\nclosure_exponent=2\noutput_every=2\nprecise_output=true\ninterpolation=2\ncavity_weight=1\nbrunone_coefficient=0.05\n");
        net=v50::read_legacy(dir);check(net.options.friction==v50::Friction::Zielke,"friction option");
        check(net.options.cavitation==v50::Cavitation::None&&net.options.reaches==8,"cavitation/reaches option");
        close(net.nodes[2].valve.closure_exponent,2,"closure exponent option");
        close(net.options.cavity_weight,1,"cavity quadrature option");
        close(net.options.brunone_coefficient,.05,"Brunone coefficient option");
        put(dir/"bad_options.dat","nud=1e-6\n");throws([&]{v50::read_options(net,dir/"bad_options.dat");},"unknown option accepted");
        put(dir/"bad_options.dat","dt=0.1\ndt=0.2\n");throws([&]{v50::read_options(net,dir/"bad_options.dat");},"duplicate option accepted");
        auto invalid=net; invalid.pipes[0].id=303;throws([&]{v50::validate_network(invalid);},"duplicate pipe ID accepted");
        invalid=net;invalid.pipes[0].diameter=0;throws([&]{v50::validate_network(invalid);},"zero diameter accepted");
        invalid=net;invalid.leaks[0].pipe_id=999;throws([&]{v50::validate_network(invalid);},"unknown leak pipe accepted");
        invalid=net;invalid.nodes[1].pump.head_curve.resize(55);throws([&]{v50::validate_network(invalid);},"truncated pump curve accepted");
        invalid=net;invalid.nodes[0].starts.push_back(101);throws([&]{v50::validate_network(invalid);},"duplicate connection accepted");
        invalid=net;invalid.options.cavity_weight=.4;throws([&]{v50::validate_network(invalid);},"unstable cavity weight accepted");
        invalid=net;invalid.options.brunone_coefficient=-.5;throws([&]{v50::validate_network(invalid);},"invalid Brunone coefficient accepted");
        auto fallback=net;fallback.probe_pipe=0;v50::validate_network(fallback);
        auto no_check=net;no_check.nodes[1].pump.check_valve=2;v50::validate_network(no_check);
        put(dir/"ioconv.TXT","303 2 1\n");
        const auto extra_probe=v50::read_legacy(dir);
        check(extra_probe.probe_pipe==303&&extra_probe.probe_grid==2&&!extra_probe.warnings.empty(),"Fortran-compatible trailing IOCONV field");
        auto flag2=get(dir/"input"/"KNINPUT.DAT");
        flag2.replace(flag2.rfind("flow units\r\n1"),13,"flow units\r\n2");
        put(dir/"input"/"KNINPUT.DAT",flag2);
        close(v50::read_legacy(dir).pipes[0].initial_flow,.2,"original display flow flag must not rescale CMS data");
        put(dir/"probe_options.dat","probe_pipe=101\nprobe_grid=1\n");
        auto override_probe=net;v50::read_options(override_probe,dir/"probe_options.dat");
        v50::validate_network(override_probe);
        check(override_probe.probe_pipe==101&&override_probe.probe_grid==1,"explicit probe override options");
        std::vector<v50::PipeState> states;
        for(const auto& pipe:net.pipes) {
            v50::PipeState s;s.id=pipe.id;s.dx=10;s.h={1.123456789,2,3};s.q_left={.1,.2,.3};
            s.q_right={.4,.5,.6};s.cavity={0,0,0};s.z={0,0,0};states.push_back(s);
        }
        v50::Diagnostics d;d.time=2;d.min_head=1;d.max_head=3;d.max_cavity=0;
        {v50::LegacyWriter writer(dir/"out",net);writer.write(0,states,d);writer.write(1,states,d);writer.write(2,states,d);writer.finish(d);}
        const auto history=get(dir/"out"/"KNP_HHISTORY.DAT");
        check(history=="  0.0000         2.000000\n  2.0000         2.000000\n","fixed-width probe output and output_every");
        std::istringstream out(get(dir/"out"/"Out.dat"));std::string line;std::getline(out,line);
        check(line.find("VCAV")!=std::string::npos,"legacy header");
        int j,id;double time,h,q,cavity;out>>j>>id>>time>>h>>q>>cavity;
        check(j==1&&id==101&&time==0,"legacy output record order");
        check(std::abs(h-static_cast<float>(1.123456789))<1e-8,"real4-compatible output precision");
        check(std::abs(q-static_cast<float>(.4))<1e-8,"legacy Q must report downstream cavity flow");
        check(get(dir/"out"/"precision.csv").find("1.123456789")!=std::string::npos,"full precision output");
        check(get(dir/"out"/"diagnostics.csv").find("max_cfl")!=std::string::npos,"diagnostics output");
        states[0].h[1]=7;
        {v50::LegacyWriter writer(dir/"fallback",fallback);writer.write(0,states,d);writer.finish(d);}
        check(get(dir/"fallback"/"KNP_HHISTORY.DAT")=="  0.0000         7.000000\n","programmatic probe fallback must select first pipe");
        fixture(dir/"bad_probe");put(dir/"bad_probe"/"ioconv.TXT","0 1\n");
        throws([&]{v50::read_legacy(dir/"bad_probe");},"legacy IOCONV zero alias accepted");
        fixture(dir/"tank");auto kn=get(dir/"tank"/"input"/"KNINPUT.DAT");kn.replace(kn.find("0 1 0 2 1 1"),11,"0 1 1 2 1 1");put(dir/"tank"/"input"/"KNINPUT.DAT",kn);
        throws([&]{v50::read_legacy(dir/"tank");},"unsupported tank accepted");
        fixture(dir/"missing");fs::remove(dir/"missing"/"database"/"pump_specific_speed"/"0.46"/"headcharcurve0.46.dat");
        throws([&]{v50::read_legacy(dir/"missing");},"missing pump curve accepted");
        for(int i=1;i<argc;++i) {const auto sample=v50::read_legacy(argv[i]);std::cout<<"Parsed "<<argv[i]<<": "<<sample.pipes.size()<<" pipes\n";}
        fs::remove_all(dir);std::cout<<"io_tests: passed\n";return 0;
    } catch(const std::exception& e) {std::cerr<<"io_tests: "<<e.what()<<"\nFixture retained at "<<dir<<'\n';return 1;}
}
