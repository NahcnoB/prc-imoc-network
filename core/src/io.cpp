#include "v50/model.hpp"
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace v50 {
namespace {
namespace fs=std::filesystem;
[[noreturn]] void fail(const std::string& s) { throw std::runtime_error(s); }
void require(bool yes,const std::string& s) { if(!yes) fail(s); }
std::string lower(std::string s) {
    for(char& c:s) c=static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}
std::string trim(const std::string& s) {
    const auto a=s.find_first_not_of(" \t\r\n");
    return a==std::string::npos ? "" : s.substr(a,s.find_last_not_of(" \t\r\n")-a+1);
}
fs::path child(const fs::path& dir,const std::string& name,bool mandatory=true) {
    std::vector<fs::path> found;
    if(fs::is_directory(dir)) for(const auto& e:fs::directory_iterator(dir))
        if(lower(e.path().filename().string())==lower(name)) found.push_back(e.path());
    require(found.size()<2,"Ambiguous case-insensitive filename: "+(dir/name).string());
    if(found.empty()) {
        if(mandatory) fail("Missing file or directory: "+(dir/name).string());
        return {};
    }
    return found.front();
}
double number(std::string s,const std::string& where) {
    for(char& c:s) if(c=='d'||c=='D') c='E';
    std::istringstream in(s); in.imbue(std::locale::classic());
    double x; char extra;
    require(bool(in>>x)&&!(in>>extra)&&std::isfinite(x),"Invalid finite number '"+s+"' in "+where);
    return x;
}
int integer(double x,const std::string& where) {
    require(std::isfinite(x)&&x==std::trunc(x)&&x>=std::numeric_limits<int>::min()
            &&x<=std::numeric_limits<int>::max(),"Expected integer in "+where);
    return static_cast<int>(x);
}
struct Records {
    fs::path file;
    std::vector<std::pair<std::size_t,std::string>> rows;
    std::size_t pos=0;
    explicit Records(const fs::path& f):file(f) {
        std::ifstream in(f); require(bool(in),"Cannot read "+f.string());
        std::string line; std::size_t n=0;
        while(std::getline(in,line)) {
            ++n; const auto comment=line.find_first_of("!#");
            if(comment!=std::string::npos) line.erase(comment);
            line=trim(line); if(line.empty()) continue;
            const unsigned char c=static_cast<unsigned char>(line.front());
            if(!(std::isdigit(c)||c=='+'||c=='-'||c=='.')) continue;
            // The human-readable END-OF-FILE marker is not a numeric record.
            if(line.rfind("---",0)==0) continue;
            rows.emplace_back(n,std::move(line));
        }
        require(!in.bad(),"Read failure in "+f.string());
    }
    std::vector<double> raw() {
        require(pos<rows.size(),"Missing numeric record in "+file.string());
        auto text=rows[pos++];
        std::replace(text.second.begin(),text.second.end(),',',' ');
        std::istringstream tokens(text.second); std::string token; std::vector<double> row;
        while(tokens>>token) row.push_back(number(token,file.string()+":"+std::to_string(text.first)));
        return row;
    }
    std::vector<double> take(std::size_t count) {
        auto row=raw();
        require(row.size()==count,"Expected "+std::to_string(count)+" columns in numeric record "+
                std::to_string(pos)+" of "+file.string()+", found "+std::to_string(row.size()));
        return row;
    }
    int id() { return integer(take(1)[0],file.string()); }
};
std::vector<double> curve(const fs::path& f) {
    Records r(f); std::vector<double> values;
    while(r.pos<r.rows.size()) {const auto row=r.raw(); values.insert(values.end(),row.begin(),row.end());}
    require(values.size()==72,"Pump characteristic curve must contain all 72 samples at 5 degree intervals: "+f.string());
    return values;
}
bool boolean(const std::string& s,const std::string& where) {
    if(lower(s)=="true"||s=="1") return true;
    if(lower(s)=="false"||s=="0") return false;
    fail("Expected true/false or 1/0 in "+where);
}
std::string fixed_field(double x,int width,int precision) {
    std::ostringstream out; out.imbue(std::locale::classic());
    out<<std::fixed<<std::setprecision(precision)<<x;
    const auto s=out.str();
    if(s.size()>static_cast<std::size_t>(width)) return std::string(width,'*');
    return std::string(width-s.size(),' ')+s;
}
}

Network read_legacy(const std::filesystem::path& case_dir) {
    Network net;
    const auto input=child(case_dir,"INPUT");
    Records kn(child(input,"KNinput.dat"));
    const auto counts=kn.take(6);
    int n[6];
    for(int i=0;i<6;++i) {
        n[i]=integer(counts[i],"KNinput component count");
        require(n[i]>=0,"Negative component count in KNinput.dat");
    }
    require(n[2]==0,"Legacy tank records are unsupported; a tank boundary model must be specified explicitly");
    const std::size_t nodes=static_cast<std::size_t>(n[0])+n[1]+n[4]+n[5];
    std::unordered_map<int,std::size_t> node_index,pipe_index;
    for(std::size_t i=0;i<nodes;++i) {
        const auto row=kn.take(3); Node node;
        node.id=integer(row[0],"node ID");
        require(node.id>0&&node_index.emplace(node.id,i).second,"Invalid or duplicate node ID "+std::to_string(node.id));
        node.kind=i<static_cast<std::size_t>(n[0])?NodeKind::Junction:
            i<static_cast<std::size_t>(n[0]+n[1])?NodeKind::Reservoir:
            i<static_cast<std::size_t>(n[0]+n[1]+n[4])?NodeKind::Pump:NodeKind::Valve;
        const int starts=integer(row[1],"start connection count"), ends=integer(row[2],"end connection count");
        require(starts>=0&&ends>=0,"Negative connection count for node "+std::to_string(node.id));
        for(int j=0;j<starts;++j) node.starts.push_back(kn.id());
        for(int j=0;j<ends;++j) node.ends.push_back(kn.id());
        net.nodes.push_back(std::move(node));
    }
    for(int i=0;i<n[3];++i) {
        const auto row=kn.take(7); Pipe p;
        p.id=integer(row[0],"pipe ID");
        require(p.id>0&&pipe_index.emplace(p.id,net.pipes.size()).second,"Invalid or duplicate pipe ID "+std::to_string(p.id));
        p.initial_head_start=row[1]; p.initial_head_end=row[2]; p.initial_flow=row[3];
        p.length=row[4]; p.diameter=row[5]/1000; p.hw_coefficient=row[6];
        net.pipes.push_back(p);
    }
    std::set<int> hydraulic_ids;
    for(std::size_t i=0;i<nodes;++i) {
        const auto row=kn.take(3); const int id=integer(row[0],"hydraulic node ID");
        require(node_index.count(id)&&hydraulic_ids.insert(id).second,"Unknown or duplicate hydraulic node ID "+std::to_string(id));
        auto& node=net.nodes[node_index.at(id)]; node.elevation=row[1];
        if(node.kind==NodeKind::Junction) node.demand=row[2];
        else if(node.kind==NodeKind::Pump) node.pump.suction_head=row[2];
        else if(node.kind==NodeKind::Valve) node.valve.outlet_head=row[2];
        // Reservoir's third column is an initial balance flow, not its head.
    }
    double rated_flow=0,rated_head=0;
    if(n[4]) { const auto row=kn.take(3); rated_flow=row[1]; rated_head=row[2]; }
    const int flowflag=kn.id();
    require(flowflag==1||flowflag==2,"Unsupported ORIGINAL FLOW UNITS flag in KNinput.dat (expected 1 or 2)");
    require(kn.pos==kn.rows.size(),"Unexpected numeric records after KNinput.dat flow-units flag");
    for(auto& node:net.nodes) {
        auto attach=[&](const std::vector<int>& ids,bool start) {
            for(int id:ids) {
                require(pipe_index.count(id),"Node "+std::to_string(node.id)+" references unknown pipe "+std::to_string(id));
                auto& p=net.pipes[pipe_index.at(id)]; int& endpoint=start?p.start_node:p.end_node;
                require(endpoint==0,"Pipe "+std::to_string(id)+" has duplicate "+(start?"start":"end")+" endpoint");
                endpoint=node.id;
            }
        };
        attach(node.starts,true); attach(node.ends,false);
        if(node.kind==NodeKind::Reservoir) {
            bool first=true;
            auto head=[&](int id,bool start) {
                const auto& p=net.pipes[pipe_index.at(id)];
                const double h=start?p.initial_head_start:p.initial_head_end;
                if(first) { node.reservoir_head=h; first=false; }
                else require(std::abs(h-node.reservoir_head)<=1e-6,"Inconsistent initial reservoir heads at node "+std::to_string(node.id));
            };
            for(int id:node.starts) head(id,true);
            for(int id:node.ends) head(id,false);
        }
    }
    Records opt(child(input,"input.dat")); const auto basic=opt.take(4);
    net.options.reaches=integer(basic[0],"reaches"); net.options.duration=basic[1];
    net.options.interpolation=integer(basic[2],"interpolation"); net.options.vapor_head=basic[3];
    Records flex(child(input,"flex.dat")); std::set<int> flex_ids;
    for(std::size_t i=0;i<net.pipes.size();++i) {
        const auto row=flex.take(5); const int id=integer(row[0],"flex pipe ID");
        require(pipe_index.count(id)&&flex_ids.insert(id).second,"Unknown or duplicate flex pipe ID "+std::to_string(id));
        auto& p=net.pipes[pipe_index.at(id)]; p.wave_speed=row[1]; p.friction_flag=row[2];
        p.roughness=row[3]/1000; p.thickness=row[4];
    }
    require(flex.pos==flex.rows.size(),"Unexpected pipe records in flex.dat");
    Records leak(child(input,"LEAK.DAT")); const int count=leak.id();
    require(count>=0,"Negative leak count");
    for(int i=0;i<count;++i) {
        const auto row=leak.take(5); Leak l;
        l.pipe_id=integer(row[0],"leak pipe ID"); l.position=row[1]/100;
        const int mode=integer(row[3],"leak area/diameter selector");
        require(mode==-1||mode==1,"Leak selector must be -1 (diameter mm) or 1 (area mm^2)");
        require(row[2]>=0,"Negative leak diameter/area");
        l.area=mode==-1?pi*row[2]*row[2]/4e6:row[2]/1e6;
        l.coefficient=row[4]; net.leaks.push_back(l);
    }
    // Historical LEAK files contain inactive rows after NL records; those rows are ignored.
    if(n[4]) {
        Records pat(child(input,"Ppattern.dat")); const auto row=pat.take(7);
        Pump common; common.scenario=integer(row[0],"pump scenario");
        common.check_valve=integer(row[1],"pump check-valve flag"); common.ramp_time=row[2];
        common.rated_rpm=row[3]; common.efficiency=row[4]; common.inertia=row[5];
        common.specific_speed=integer(row[6],"pump specific-speed selector");
        common.rated_flow=rated_flow; common.rated_head=rated_head;
        require(common.specific_speed>=1&&common.specific_speed<=4,"Pump specific-speed selector must be 1..4");
        const std::string speed[]={"0.46","1.61","2.78","4.94"}; const auto s=speed[common.specific_speed-1];
        const auto database=child(child(child(case_dir,"DATABASE"),"PUMP_SPECIFIC_SPEED"),s);
        common.head_curve=curve(child(database,"HEADCHARCURVE"+s+".DAT"));
        common.torque_curve=curve(child(database,"TORQCHARCURVE"+s+".DAT"));
        for(auto& node:net.nodes) if(node.kind==NodeKind::Pump) {
            const double suction=node.pump.suction_head; node.pump=common; node.pump.suction_head=suction;
        }
        if(n[4]>1) net.warnings.push_back("Multiple pumps share the legacy Ppattern and rated-curve record.");
    }
    if(n[5]) {
        Records pat(child(input,"Vpattern.dat")); const auto row=pat.take(2);
        Valve common; common.type=integer(row[0],"valve type"); common.closing_time=row[1];
        require(common.type>=1&&common.type<=5,"Valve type must be 1..5; legacy user-defined type -1 has no defined usable curve format");
        Records table(child(input,"VALVECURVE.DAT"));
        for(int i=0;i<21;++i) {
            const auto values=table.take(10); const auto col=static_cast<std::size_t>(2*(common.type-1));
            require(std::abs(values[col]-5*i)<1e-8,"Valve curve must sample closure 0..100 percent in 5 percent steps");
            common.opening.push_back(values[col+1]/100);
        }
        for(auto& node:net.nodes) if(node.kind==NodeKind::Valve) {
            const double outlet=node.valve.outlet_head; node.valve=common; node.valve.outlet_head=outlet;
        }
        if(n[5]>1) net.warnings.push_back("Multiple valves share the legacy Vpattern record.");
    }
    Records probe(child(case_dir,"IOCONV.txt")); const auto p=probe.raw();
    require(p.size()>=2,"IOCONV requires a pipe ID and grid index");
    if(p.size()>2) net.warnings.push_back("Trailing IOCONV fields are ignored, matching the legacy two-variable READ.");
    net.probe_pipe=integer(p[0],"probe pipe ID"); net.probe_grid=integer(p[1],"probe grid index");
    require(net.probe_pipe>0,"IOCONV must specify a positive external pipe ID");
    const auto extras=child(input,"cpp_options.dat",false);
    if(!extras.empty()) read_options(net,extras);
    validate_network(net);
    return net;
}

void read_options(Network& net,const std::filesystem::path& file) {
    std::ifstream in(file); require(bool(in),"Cannot read options: "+file.string());
    std::string line; std::set<std::string> keys; std::size_t lineno=0;
    while(std::getline(in,line)) {
        ++lineno; const auto comment=line.find_first_of("#!");
        if(comment!=std::string::npos) line.erase(comment);
        line=trim(line); if(line.empty()) continue;
        const auto eq=line.find('='); const std::string where=file.string()+":"+std::to_string(lineno);
        require(eq!=std::string::npos,"Expected key=value in "+where);
        const auto key=lower(trim(line.substr(0,eq))),value=trim(line.substr(eq+1));
        require(keys.insert(key).second,"Duplicate option '"+key+"' in "+where);
        auto numeric=[&]{return number(value,where);}; auto whole=[&]{return integer(numeric(),where);};
        auto& o=net.options;
        if(key=="friction") {
            const auto f=lower(value);
            if(f=="legacy") o.friction=Friction::Legacy;
            else if(f=="fixed") o.friction=Friction::Fixed;
            else if(f=="quasi") o.friction=Friction::QuasiSteady;
            else if(f=="brunone") o.friction=Friction::Brunone;
            else if(f=="zielke") o.friction=Friction::Zielke;
            else fail("Unknown friction model in "+where);
        } else if(key=="cavitation") {
            if(lower(value)=="none") o.cavitation=Cavitation::None;
            else if(lower(value)=="dvcm") o.cavitation=Cavitation::DVCM;
            else fail("Unknown cavitation model in "+where);
        } else if(key=="nu") o.viscosity=numeric();
        else if(key=="rho") o.density=numeric();
        else if(key=="vapor_head") o.vapor_head=numeric();
        else if(key=="dt") o.dt=numeric();
        else if(key=="reaches") o.reaches=whole();
        else if(key=="duration") o.duration=numeric();
        else if(key=="interpolation") o.interpolation=whole();
        else if(key=="cavity_weight") o.cavity_weight=numeric();
        else if(key=="brunone_coefficient") o.brunone_coefficient=numeric();
        else if(key=="probe_pipe") net.probe_pipe=whole();
        else if(key=="probe_grid") net.probe_grid=whole();
        else if(key=="closure_exponent") {
            const double exponent=numeric(); require(exponent>=0,"closure_exponent must be nonnegative");
            for(auto& node:net.nodes) if(node.kind==NodeKind::Valve) node.valve.closure_exponent=exponent;
        } else if(key=="output_every") o.output_every=whole();
        else if(key=="precise_output") o.precise_output=boolean(value,where);
        else if(key=="allow_subvapor") o.allow_subvapor=boolean(value,where);
        else fail("Unknown C++ option '"+key+"' in "+where);
    }
    require(!in.bad(),"Read failure in "+file.string());
}

void validate_network(const Network& net) {
    const auto& o=net.options;
    require(!net.pipes.empty()&&!net.nodes.empty(),"Network must contain pipes and nodes");
    require(o.reaches>=1&&o.output_every>=1,"reaches and output_every must be positive integers");
    require(o.interpolation>=0&&o.interpolation<=4,"Legacy interpolation code must be 0..4");
    auto finite=[](double x){return std::isfinite(x);};
    require(finite(o.duration)&&o.duration>=0&&finite(o.dt)&&o.dt>=0,"duration and dt must be finite and nonnegative");
    require(finite(o.initial_continuity_tolerance)&&o.initial_continuity_tolerance>=0,
            "Initial continuity tolerance must be finite and nonnegative (m^3/s)");
    require(finite(o.gravity)&&o.gravity>0&&finite(o.density)&&o.density>0&&finite(o.viscosity)&&o.viscosity>0,"Gravity, density and kinematic viscosity must be finite and positive");
    require(finite(o.vapor_head),"Vapor pressure head must be finite");
    require(finite(o.cavity_weight)&&o.cavity_weight>=.5&&o.cavity_weight<=1,"Cavity integration weight must lie in [0.5,1]");
    require(finite(o.brunone_coefficient)&&(o.brunone_coefficient==-1||o.brunone_coefficient>=0),"Brunone coefficient must be -1 (automatic) or nonnegative");
    require(finite(o.young_modulus)&&o.young_modulus>0&&finite(o.bulk_modulus)&&o.bulk_modulus>0&&finite(o.poisson)&&std::abs(o.poisson)<1,"Invalid elastic wave-speed material parameters");
    std::unordered_map<int,const Pipe*> pipes; std::unordered_map<int,const Node*> nodes;
    for(const auto& p:net.pipes) require(p.id>0&&pipes.emplace(p.id,&p).second,"Invalid or duplicate pipe ID");
    for(const auto& n:net.nodes) require(n.id>0&&nodes.emplace(n.id,&n).second,"Invalid or duplicate node ID");
    std::set<int> device_nodes,pump_ids,valve_ids;
    auto device_ports=[&](int id,int up,int down,const std::string& type) {
        require(id>0&&up!=down&&nodes.count(up)&&nodes.count(down),type+": invalid ID or endpoint nodes");
        for(int port:{up,down}) {
            require(nodes.at(port)->kind==NodeKind::Junction||nodes.at(port)->kind==NodeKind::Reservoir,
                    type+": ports must be ordinary junctions or prescribed-head boundaries");
            device_nodes.insert(port);
        }
    };
    for(const auto& p:net.constant_speed_pumps) {
        const auto name="Constant-speed pump "+std::to_string(p.id);
        device_ports(p.id,p.upstream_node,p.downstream_node,name);
        require(pump_ids.insert(p.id).second,name+": duplicate ID");
        require(finite(p.head_a0)&&finite(p.head_a1)&&finite(p.head_a2)&&finite(p.initial_flow)&&p.initial_flow>=0,
                name+": coefficients must be finite and initial flow nonnegative");
        require(p.allow_negative_head_extrapolation||p.head_a0+p.initial_flow*(p.head_a1+p.head_a2*p.initial_flow)>=0,
                name+": negative initial pump head gain is unsupported");
        require(!p.non_return||p.head_a0>=0,name+": non-return pump requires nonnegative shutoff head");
    }
    for(const auto& v:net.resistance_valves) {
        const auto name="Resistance valve "+std::to_string(v.id);
        device_ports(v.id,v.upstream_node,v.downstream_node,name);
        require(valve_ids.insert(v.id).second,name+": duplicate ID");
        require(finite(v.resistance)&&v.resistance>=0&&finite(v.initial_flow),name+": invalid resistance or initial flow");
        const auto& s=v.conductance;
        const auto& ramp=v.smooth_ramp;
        if(ramp.enabled) {
            require(s.times.empty()&&s.values.empty(),name+": smooth ramp and tabulated conductance are mutually exclusive");
            require(finite(ramp.start)&&ramp.start>=0&&finite(ramp.duration)&&ramp.duration>0&&finite(ramp.start+ramp.duration),
                    name+": smooth-ramp start/duration must be finite, nonnegative/positive");
            require(finite(ramp.final_conductance)&&ramp.final_conductance>=0&&ramp.final_conductance<=1,
                    name+": smooth-ramp final conductance must lie in [0,1]");
        }
        require(s.times.size()==s.values.size(),name+": conductance times and values must have equal sizes");
        for(std::size_t i=0;i<s.times.size();++i) {
            require(finite(s.times[i])&&(i==0||s.times[i]>s.times[i-1]),name+": conductance times must be finite and strictly increasing");
            require(finite(s.values[i])&&s.values[i]>=0&&s.values[i]<=1,name+": conductance must lie in [0,1]");
        }
        require(s.times.empty()||(s.times.front()<=0&&s.times.back()>=o.duration),name+": conductance must cover the complete simulation interval");
    }
    for(const auto& p:net.pipes) {
        const auto label="Pipe "+std::to_string(p.id)+": ";
        require(nodes.count(p.start_node)&&nodes.count(p.end_node)&&p.start_node!=p.end_node,label+"invalid endpoints");
        require(finite(p.length)&&p.length>0&&finite(p.diameter)&&p.diameter>0,label+"length and diameter must be positive");
        require(p.reaches>=0,label+"fixed reaches must be nonnegative");
        require(finite(p.wave_speed)&&(p.wave_speed>0||p.wave_speed==-1),label+"wave speed must be positive or -1 for Korteweg");
        require(finite(p.thickness)&&p.thickness>=0&&(p.wave_speed!=-1||p.thickness>0),label+"Korteweg wave speed requires positive wall thickness (m)");
        require(finite(p.roughness)&&p.roughness>=0&&finite(p.friction_flag),label+"invalid friction parameters");
        require(finite(p.initial_head_start)&&finite(p.initial_head_end)&&finite(p.initial_flow),label+"non-finite initial state");
        require(finite(p.hw_coefficient)&&p.hw_coefficient>0,label+"Hazen-Williams coefficient must be positive");
    }
    std::unordered_map<int,int> starts,ends;
    for(const auto& n:net.nodes) {
        const auto label="Node "+std::to_string(n.id)+": ";
        require(finite(n.elevation)&&finite(n.demand)&&finite(n.reservoir_head),label+"non-finite hydraulic data");
        require(finite(n.initial_head)||std::isnan(n.initial_head),label+"initial head must be finite or unspecified (NaN)");
        require(finite(n.demand_coefficient)&&n.demand_coefficient>=0,label+"pressure-demand coefficient must be finite and nonnegative");
        require(!n.pressure_dependent_demand||(n.kind==NodeKind::Junction&&n.demand>=0),label+"pressure-dependent demand requires a nonnegative junction withdrawal");
        require(n.pressure_dependent_demand||n.demand_coefficient==0,label+"nonzero pressure-demand coefficient requires enabling that law");
        require(!n.fixed_head_tank||n.kind==NodeKind::Reservoir,label+"frozen tank requires a prescribed-head boundary");
        const auto& ramp=n.demand_ramp;
        require(finite(ramp.start)&&ramp.start>=0&&finite(ramp.duration)&&ramp.duration>=0&&finite(ramp.multiplier)&&ramp.multiplier>=0,label+"invalid withdrawal ramp");
        require(!ramp.enabled||n.kind==NodeKind::Junction,label+"withdrawal ramp requires a junction");
        require(!n.starts.empty()||!n.ends.empty()||device_nodes.count(n.id),label+"unconnected node");
        require(!n.starts.empty()||!n.ends.empty()||n.kind==NodeKind::Reservoir||finite(n.initial_head),
                label+"device-only junction requires an explicit initial head");
        for(int id:n.starts) {
            require(pipes.count(id)&&pipes.at(id)->start_node==n.id,label+"invalid starting pipe reference"); ++starts[id];
        }
        for(int id:n.ends) {
            require(pipes.count(id)&&pipes.at(id)->end_node==n.id,label+"invalid ending pipe reference"); ++ends[id];
        }
        if(n.kind==NodeKind::Pump||n.kind==NodeKind::Valve)
            require(n.starts.size()<=1&&n.ends.size()<=1,label+"pump/valve requires a terminal or one inlet and one outlet");
        if(n.kind==NodeKind::Pump) {
            const auto& p=n.pump;
            require(p.scenario>=1&&p.scenario<=3&&p.check_valve>=0&&p.check_valve<=2,label+"unsupported pump scenario/check-valve flag");
            require(finite(p.rated_flow)&&p.rated_flow>0&&finite(p.rated_head)&&p.rated_head>0&&finite(p.rated_rpm)&&p.rated_rpm>0,label+"pump rated flow, head, and rpm must be positive");
            require(finite(p.efficiency)&&p.efficiency>0&&p.efficiency<=1&&finite(p.inertia)&&p.inertia>0,label+"invalid pump efficiency/inertia");
            require(finite(p.ramp_time)&&p.ramp_time>=0&&finite(p.suction_head),label+"invalid pump timing/head");
            require(p.head_curve.size()==72&&p.torque_curve.size()==72,label+"pump requires full 72-sample head and torque characteristics");
            for(double x:p.head_curve) require(finite(x),label+"non-finite pump head curve");
            for(double x:p.torque_curve) require(finite(x),label+"non-finite pump torque curve");
        }
        if(n.kind==NodeKind::Valve) {
            const auto& v=n.valve;
            require(v.type>=1&&v.type<=5&&finite(v.closing_time)&&v.closing_time>=0&&finite(v.start_time)&&v.start_time>=0,label+"invalid valve type/timing");
            require(finite(v.outlet_head)&&finite(v.closure_exponent)&&v.closure_exponent>=0,label+"invalid valve outlet head/exponent");
            if(v.closure_exponent==0) require(v.opening.size()==21,label+"legacy valve requires 21 opening samples");
            for(double x:v.opening) require(finite(x)&&x>=0&&x<=1,label+"valve opening must lie in [0,1]");
        }
    }
    for(const auto& p:net.pipes) require(starts[p.id]==1&&ends[p.id]==1,"Pipe "+std::to_string(p.id)+" must occur once at each endpoint");
    for(const auto& l:net.leaks) {
        require(pipes.count(l.pipe_id),"Leak references an unknown pipe");
        require(finite(l.position)&&l.position>0&&l.position<1,"Leak position must be strictly inside a pipe (0..100 percent exclusive)");
        require(finite(l.area)&&l.area>=0&&finite(l.coefficient)&&l.coefficient>=0,"Leak area and discharge coefficient must be nonnegative");
    }
    std::set<int> turbine_ids;
    for(const auto& t:net.turbines) {
        require(t.id>0&&turbine_ids.insert(t.id).second,"Invalid or duplicate turbine ID");
        require(t.upstream_node!=t.downstream_node&&nodes.count(t.upstream_node)&&nodes.count(t.downstream_node),
                "Turbine "+std::to_string(t.id)+": invalid port node IDs");
        require(nodes.at(t.upstream_node)->kind==NodeKind::Junction&&nodes.at(t.downstream_node)->kind==NodeKind::Junction,
                "Turbine "+std::to_string(t.id)+": both ports must be distinct pipe-connected junctions");
        validate_turbine(t,o.duration);
    }
    // Programmatically built cases may leave the probe unset. File input must
    // still name an actual positive external ID (checked by read_legacy).
    require((net.probe_pipe==0||pipes.count(net.probe_pipe))&&net.probe_grid>=1,"Invalid IOCONV probe pipe/grid");
}

struct LegacyWriter::Impl {
    Network net;
    std::ofstream out,history,precise,diagnostics,error,event,summary;
    std::size_t samples=0;
    bool finished=false;
    double previous_time=-1;
};
LegacyWriter::LegacyWriter(const std::filesystem::path& dir,const Network& net):p_(nullptr) {
    auto p=std::make_unique<Impl>(); p->net=net;
    require(!net.pipes.empty()&&net.options.output_every>0,"Output requires pipes and a positive output_every");
    if(p->net.probe_pipe==0) p->net.probe_pipe=net.pipes.front().id;
    std::filesystem::create_directories(dir);
    auto open=[&](std::ofstream& stream,const char* name) {
        stream.open(dir/name); stream.imbue(std::locale::classic());
        require(bool(stream),"Cannot write "+(dir/name).string());
    };
    open(p->out,"Out.dat"); open(p->history,"KNP_HHISTORY.DAT");
    open(p->diagnostics,"diagnostics.csv"); open(p->error,"ERRORLOG.TXT");
    open(p->event,"EVENTLOG.TXT"); open(p->summary,"SUMMARY.DAT");
    p->out<<" J      I       T            H              Q             VCAV\n";
    p->diagnostics<<"time,dt,steps,max_cfl,max_junction_residual,min_head,max_head,max_cavity\n";
    if(net.options.precise_output) {
        open(p->precise,"precision.csv");
        p->precise<<"time,pipe_id,grid_index,x,head,q_left,q_right,cavity_volume,elevation\n";
    }
    for(const auto& warning:net.warnings) p->event<<"WARNING: "<<warning<<'\n';
    p_=p.release();
}
LegacyWriter::~LegacyWriter() { delete p_; }
void LegacyWriter::write(double time,const std::vector<PipeState>& states,const Diagnostics& d) {
    require(!p_->finished,"Cannot write after LegacyWriter::finish");
    require(std::isfinite(time)&&time>=p_->previous_time,"Output time must be finite and nondecreasing");
    p_->previous_time=time;
    const bool selected=(p_->samples++%static_cast<std::size_t>(p_->net.options.output_every)==0)
        ||time>=p_->net.options.duration;
    if(!selected) return;
    std::unordered_map<int,const PipeState*> map;
    for(const auto& s:states) require(map.emplace(s.id,&s).second,"Duplicate output pipe state");
    const PipeState* probe=nullptr;
    for(const auto& pipe:p_->net.pipes) {
        require(map.count(pipe.id),"Missing output state for pipe "+std::to_string(pipe.id));
        const auto& s=*map.at(pipe.id); const auto size=s.h.size();
        require(size>0&&s.q_left.size()==size&&s.q_right.size()==size&&s.cavity.size()==size&&s.z.size()==size,"Inconsistent output state vector sizes");
        if(pipe.id==p_->net.probe_pipe) probe=&s;
        for(std::size_t j=0;j<size;++j) {
            require(std::isfinite(s.h[j])&&std::isfinite(s.q_left[j])&&std::isfinite(s.q_right[j])&&std::isfinite(s.cavity[j]),"Non-finite hydraulic state at output");
            p_->out<<j+1<<' '<<pipe.id<<' '<<std::setprecision(9)<<std::defaultfloat
                <<static_cast<float>(time)<<' '<<static_cast<float>(s.h[j])<<' '
                <<static_cast<float>(s.q_right[j])<<' '<<static_cast<float>(s.cavity[j])<<'\n';
            if(p_->net.options.precise_output) p_->precise<<std::setprecision(17)<<time<<','<<pipe.id<<','<<j+1<<','
                <<j*s.dx<<','<<s.h[j]<<','<<s.q_left[j]<<','<<s.q_right[j]<<','<<s.cavity[j]<<','<<s.z[j]<<'\n';
        }
    }
    require(probe&&static_cast<std::size_t>(p_->net.probe_grid)<=probe->h.size(),"IOCONV probe grid exceeds generated pipe grid");
    p_->history<<fixed_field(time,8,4)<<"     "<<fixed_field(probe->h[p_->net.probe_grid-1],12,6)<<'\n';
    p_->diagnostics<<std::setprecision(17)<<time<<','<<d.dt<<','<<d.steps<<','<<d.max_cfl<<','
        <<d.max_junction_residual<<','<<d.min_head<<','<<d.max_head<<','<<d.max_cavity<<'\n';
    require(bool(p_->out)&&bool(p_->history)&&bool(p_->diagnostics)&&(!p_->net.options.precise_output||bool(p_->precise)),"Output write failure");
}
void LegacyWriter::finish(const Diagnostics& d) {
    if(p_->finished) return;
    p_->summary<<"************* K-NPULSE C++ SUMMARY *************\n"
        <<"NUMBER OF PIPES : "<<p_->net.pipes.size()<<"\nNUMBER OF NODES : "<<p_->net.nodes.size()
        <<"\nTOTAL SIMULATION TIME : "<<std::setprecision(17)<<d.time<<" SECOND\n"
        <<"SYSTEM HMAX : "<<d.max_head<<" M\nSYSTEM HMIN : "<<d.min_head<<" M\n"
        <<"MAX CAVITY VOLUME : "<<d.max_cavity<<" M3\nSTEPS : "<<d.steps
        <<"\n*************** SUMMARY END ***************\n";
    p_->event<<"COMPLETED at time "<<std::setprecision(17)<<d.time<<" s\n";
    for(auto* stream:{&p_->out,&p_->history,&p_->diagnostics,&p_->error,&p_->event,&p_->summary}) {
        stream->flush(); require(bool(*stream),"Output flush failure");
    }
    if(p_->net.options.precise_output) {p_->precise.flush();require(bool(p_->precise),"Precision output flush failure");}
    p_->finished=true;
}
}
