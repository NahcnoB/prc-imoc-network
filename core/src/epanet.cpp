#include "v50/epanet.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

namespace v50 {
namespace {
namespace fs=std::filesystem;
void require(bool yes,const std::string& message) {if(!yes) throw std::runtime_error("EPANET: "+message);}
// ABI declarations and integer constants verified against the official v2.2
// epanet2_2.h / epanet2_enums.h, commit 4d8d82ddc260fce216af9321fc3d9a4646ac6827.
// No INP numeric records, patterns, demand categories or curves are parsed here.
using Project=void*;
enum { NODECOUNT=0,LINKCOUNT=2,PATCOUNT=3,CURVECOUNT=4,CONTROLCOUNT=5,RULECOUNT=6 };
enum { JUNCTION=0,RESERVOIR=1,TANK=2,PIPE=1,PUMP_LINK=2,TCV=7 };
enum { ELEVATION=0,PATTERN=2,EMITTER=3,DEMAND=9,HEAD=10 };
enum { DIAMETER=0,LENGTH=1,ROUGHNESS=2,MINORLOSS=3,INITSTATUS=4,INITSETTING=5,FLOW=8,STATUS=11,LINKPATTERN=15 };
enum { HEADLOSSFORM=7,SP_GRAVITY=12,SP_VISCOS=13 };
enum { HW=0,DW=1,CM=2 };
struct Api {
    void* library=nullptr;
    fs::path loaded;
    int (*create)(Project*)=nullptr,(*destroy)(Project)=nullptr;
    int (*open)(Project,const char*,const char*,const char*)=nullptr;
    int (*close)(Project)=nullptr,(*openH)(Project)=nullptr,(*initH)(Project,int)=nullptr;
    int (*runH)(Project,long*)=nullptr,(*nextH)(Project,long*)=nullptr,(*closeH)(Project)=nullptr;
    int (*version)(int*)=nullptr,(*error)(int,char*,int)=nullptr;
    int (*count)(Project,int,int*)=nullptr,(*flowunits)(Project,int*)=nullptr;
    int (*nodetype)(Project,int,int*)=nullptr,(*linktype)(Project,int,int*)=nullptr;
    int (*nodeid)(Project,int,char*)=nullptr,(*linkid)(Project,int,char*)=nullptr;
    int (*nodevalue)(Project,int,int,double*)=nullptr,(*linkvalue)(Project,int,int,double*)=nullptr;
    int (*linknodes)(Project,int,int*,int*)=nullptr;
    int (*option)(Project,int,double*)=nullptr,(*statistic)(Project,int,double*)=nullptr;
    int (*demandmodel)(Project,int*,double*,double*,double*)=nullptr;
    int (*numdemands)(Project,int,int*)=nullptr,(*demandpattern)(Project,int,int,int*)=nullptr;
    int (*patternlen)(Project,int,int*)=nullptr,(*patternvalue)(Project,int,int,double*)=nullptr;
    int (*patternid)(Project,int,char*)=nullptr,(*qualtype)(Project,int*,int*)=nullptr;
    int (*headcurve)(Project,int,int*)=nullptr,(*curvelen)(Project,int,int*)=nullptr;
    int (*curvevalue)(Project,int,int,double*,double*)=nullptr;
    template<class T> void bind(T& target,const char* name) {
        target=reinterpret_cast<T>(dlsym(library,name));
        require(target!=nullptr,"toolkit lacks required EPANET 2.2 API symbol "+std::string(name));
    }
    explicit Api(const fs::path& requested) {
        std::vector<std::string> candidates;
        if(!requested.empty()) candidates.push_back(requested.string());
        else if(const char* env=std::getenv("V50_EPANET_LIBRARY")) candidates.emplace_back(env);
        else candidates={".deps/epanet-2.2/lib/libepanet2.dylib",".deps/epanet-2.2/lib/libepanet2.so","libepanet2.dylib","libepanet2.so"};
        std::string errors;
        for(const auto& name:candidates) {
            library=dlopen(name.c_str(),RTLD_NOW|RTLD_LOCAL);
            if(library) {loaded=name;break;}
            const char* why=dlerror();errors+="\n  "+name+": "+(why?why:"load failed");
        }
        require(library,"cannot load the official EPANET 2.2 toolkit; run tools/bootstrap_epanet.sh or set V50_EPANET_LIBRARY."+errors);
        try {
#define BIND(member,name) bind(member,"EN_" name)
            BIND(create,"createproject");BIND(destroy,"deleteproject");BIND(open,"open");BIND(close,"close");
            BIND(openH,"openH");BIND(initH,"initH");BIND(runH,"runH");BIND(nextH,"nextH");BIND(closeH,"closeH");
            BIND(version,"getversion");BIND(error,"geterror");BIND(count,"getcount");BIND(flowunits,"getflowunits");
            BIND(nodetype,"getnodetype");BIND(linktype,"getlinktype");BIND(nodeid,"getnodeid");BIND(linkid,"getlinkid");
            BIND(nodevalue,"getnodevalue");BIND(linkvalue,"getlinkvalue");BIND(linknodes,"getlinknodes");
            BIND(option,"getoption");BIND(statistic,"getstatistic");BIND(demandmodel,"getdemandmodel");
            BIND(numdemands,"getnumdemands");BIND(demandpattern,"getdemandpattern");BIND(patternlen,"getpatternlen");
            BIND(patternvalue,"getpatternvalue");BIND(patternid,"getpatternid");BIND(qualtype,"getqualtype");
            BIND(headcurve,"getheadcurveindex");BIND(curvelen,"getcurvelen");BIND(curvevalue,"getcurvevalue");
#undef BIND
            Dl_info info{};
            if(dladdr(reinterpret_cast<void*>(version),&info)&&info.dli_fname) loaded=fs::weakly_canonical(info.dli_fname);
        } catch(...) {dlclose(library);library=nullptr;throw;}
    }
    ~Api() {if(library) dlclose(library);}
    void check(int code,const std::string& operation) const {
        if(code==0) return;
        char message[256]={};error(code,message,256);
        throw std::runtime_error("EPANET: "+operation+" returned "+std::to_string(code)+": "+message+". No hydraulic warning is accepted as a valid initial snapshot.");
    }
};
struct Session {
    Api& api;Project project=nullptr;bool opened=false,hydraulics=false;
    explicit Session(Api& a):api(a) {api.check(api.create(&project),"EN_createproject");}
    ~Session() {if(hydraulics) api.closeH(project);if(opened) api.close(project);if(project) api.destroy(project);}
};
struct Temporary {
    fs::path directory;
    Temporary() {
        auto s=(fs::temp_directory_path()/"v50_epanet_XXXXXX").string();
        std::vector<char> value(s.begin(),s.end());value.push_back('\0');
        const char* p=mkdtemp(value.data());require(p,"cannot create temporary toolkit report directory");directory=p;
    }
    ~Temporary() {std::error_code ec;fs::remove_all(directory,ec);}
};
std::string read_text(const fs::path& path) {
    std::ifstream f(path,std::ios::binary);return {std::istreambuf_iterator<char>(f),{}};
}
std::string fingerprint(const fs::path& path) {
    std::ifstream in(path,std::ios::binary);require(bool(in),"cannot read input "+path.string());
    std::uint64_t h=14695981039346656037ULL;char c;
    while(in.get(c)) {h^=static_cast<unsigned char>(c);h*=1099511628211ULL;}
    require(!in.bad(),"input read failure");
    std::ostringstream out;out<<"fnv1a64:"<<std::hex<<std::setfill('0')<<std::setw(16)<<h;return out.str();
}
std::string csv(const std::string& s) {
    std::string out="\"";for(char c:s) {if(c=='\"') out+='\"';out+=c;}return out+'\"';
}
}

EpanetImportResult read_epanet(const fs::path& inp,const EpanetImportOptions& options) {
    require(!options.ptsnet_initial_advance||options.ptsnet_compatibility,"PTSNet initial advance requires its explicit compatibility mode");
    require(!options.require_initial_equilibrium||!options.ptsnet_initial_advance,
            "steady initial state requires EN_runH at t=0 without PTSNet initial advance");
    require(std::isfinite(options.wave_speed)&&options.wave_speed>0,"wave_speed must be explicitly supplied in m/s; INP has no transient wave speed");
    require(fs::is_regular_file(inp),"input file does not exist: "+inp.string());
    EpanetImportResult result;result.source_input=fs::weakly_canonical(inp);result.source_fingerprint=fingerprint(inp);
    Api api(options.toolkit_library);result.toolkit_library=api.loaded;
    api.check(api.version(&result.toolkit_version),"EN_getversion");
    require(result.toolkit_version>=20200&&result.toolkit_version<20300,"only the EPANET 2.2 ABI/semantics are verified; found version "+std::to_string(result.toolkit_version));
    Temporary temp;Session session(api);const auto ph=session.project;
    const auto report=temp.directory/"epanet.rpt";
    const int opened=api.open(ph,result.source_input.string().c_str(),report.string().c_str(),"");
    session.opened=opened==0;api.check(opened,"EN_open (input parsing)");
    auto count=[&](int what){int v=0;api.check(api.count(ph,what,&v),"EN_getcount");return v;};
    auto nodevalue=[&](int i,int what){double v=0;api.check(api.nodevalue(ph,i,what,&v),"EN_getnodevalue");require(std::isfinite(v),"non-finite node property");return v;};
    auto linkvalue=[&](int i,int what){double v=0;api.check(api.linkvalue(ph,i,what,&v),"EN_getlinkvalue");require(std::isfinite(v),"non-finite link property");return v;};
    auto option=[&](int what){double v=0;api.check(api.option(ph,what,&v),"EN_getoption");return v;};
    require(count(CONTROLCOUNT)==0&&count(RULECOUNT)==0,"simple/rule-based controls require transient event translation and are unsupported");
    int demand_model=0;double pmin=0,preq=0,pexp=0;
    api.check(api.demandmodel(ph,&demand_model,&pmin,&preq,&pexp),"EN_getdemandmodel");
    require(demand_model==0,"pressure-dependent demands require a matching transient demand law (PDA unsupported)");
    int flow_units=0;api.check(api.flowunits(ph,&flow_units),"EN_getflowunits");
    const std::array<const char*,10> unit_names{{"CFS","GPM","MGD","IMGD","AFD","LPS","LPM","MLD","CMH","CMD"}};
    const std::array<double,10> flow_factors{{.028316846592,.003785411784/60,.003785411784*1e6/86400,.00454609*1e6/86400,1233.48183754752/86400,.001,.001/60,1000./86400,1./3600,1./86400}};
    require(flow_units>=0&&flow_units<10,"unsupported EPANET flow unit code");
    result.source_flow_units=unit_names[flow_units];
    const bool us=flow_units<=4;const double length_scale=us?.3048:1,diameter_scale=us?.0254:.001,q_scale=flow_factors[flow_units];
    const int formula=static_cast<int>(option(HEADLOSSFORM));
    require(formula==HW||formula==DW,"Chezy-Manning is not an implemented transient friction model");
    require(formula!=HW||options.allow_hazen_williams_fixed_darcy,"Hazen-Williams requires explicit allow_hazen_williams_fixed_darcy; H-W roughness is not a Darcy roughness length");
    result.headloss_formula=formula==HW?"H-W":"D-W";
    auto& net=result.network;net.options.friction=Friction::Fixed;net.options.cavitation=Cavitation::None;
    if(options.ptsnet_compatibility) net.options.gravity=9.807; // pinned upstream constants.py
    net.options.viscosity=option(SP_VISCOS)*1.1e-5*.3048*.3048;
    net.options.density=1000*option(SP_GRAVITY);
    const int nn=count(NODECOUNT),nl=count(LINKCOUNT);
    require(nn>0&&nl>0,"input must contain connected nodes and pipes");
    std::set<int> used_patterns;
    for(int i=1;i<=nn;++i) {
        char id[32]={};int type=0;api.check(api.nodeid(ph,i,id),"EN_getnodeid");api.check(api.nodetype(ph,i,&type),"EN_getnodetype");
        require(type==JUNCTION||type==RESERVOIR||(type==TANK&&options.ptsnet_compatibility),"node '"+std::string(id)+"' is a tank; tank transient boundaries require explicit ptsnet_compatibility (fixed head)");
        require(nodevalue(i,EMITTER)==0,"node '"+std::string(id)+"' has an emitter requiring an explicit transient leakage law");
        Node n;n.id=i;n.kind=type!=JUNCTION?NodeKind::Reservoir:NodeKind::Junction;n.elevation=type==RESERVOIR?0:nodevalue(i,ELEVATION)*length_scale;
        n.fixed_head_tank=type==TANK;
        // EPANET reservoir ELEVATION is water-surface head, not pipe-port ground elevation.
        net.nodes.push_back(n);result.node_ids.push_back({i,id});
        if(type==JUNCTION) {
            int demands=0;api.check(api.numdemands(ph,i,&demands),"EN_getnumdemands");
            for(int j=1;j<=demands;++j) {int pat=0;api.check(api.demandpattern(ph,i,j,&pat),"EN_getdemandpattern");if(pat>0) used_patterns.insert(pat);}
        } else if(type==RESERVOIR) {const int pat=static_cast<int>(nodevalue(i,PATTERN));if(pat>0) used_patterns.insert(pat);}
    }
    for(int pat:used_patterns) {
        int n=0;api.check(api.patternlen(ph,pat,&n),"EN_getpatternlen");double first=0;bool varies=false;
        for(int j=1;j<=n;++j) {double v=0;api.check(api.patternvalue(ph,pat,j,&v),"EN_getpatternvalue");if(j==1) first=v;else varies=varies||v!=first;}
        if(varies) {
            char id[32]={};api.check(api.patternid(ph,pat,id),"EN_getpatternid");
            require(options.freeze_patterns_at_start,"used pattern '"+std::string(id)+"' varies with time; explicitly choose freeze_patterns_at_start or implement its transient schedule");
            net.warnings.push_back("EPANET pattern '"+std::string(id)+"' is explicitly frozen at the selected toolkit snapshot; see hydraulic_time_s.");
        }
    }
    for(int i=1;i<=nl;++i) {
        char id[32]={};int type=0,from=0,to=0;api.check(api.linkid(ph,i,id),"EN_getlinkid");api.check(api.linktype(ph,i,&type),"EN_getlinktype");
        require(type==PIPE||(options.ptsnet_compatibility&&(type==PUMP_LINK||type==TCV)),"link '"+std::string(id)+"' is not an ordinary pipe (device translation requires explicit supported benchmark mode)");
        require(linkvalue(i,INITSTATUS)==1,"closed pipe '"+std::string(id)+"' requires an explicit transient isolation model");
        if(type!=PIPE) {
            if(type==PUMP_LINK) {
                require(linkvalue(i,INITSETTING)==1&&linkvalue(i,LINKPATTERN)==0,"PTSNet pump mode requires constant unit speed and no pump pattern");
                result.pump_ids.push_back({i,id});
            } else result.valve_ids.push_back({i,id});
            continue;
        }
        require(linkvalue(i,MINORLOSS)==0,"pipe '"+std::string(id)+"' has a minor-loss coefficient; distributed-friction replacement would change its model");
        api.check(api.linknodes(ph,i,&from,&to),"EN_getlinknodes");
        Pipe p;p.id=i;p.start_node=from;p.end_node=to;p.length=linkvalue(i,LENGTH)*length_scale;p.diameter=linkvalue(i,DIAMETER)*diameter_scale;
        p.wave_speed=options.wave_speed;p.thickness=0;
        const double roughness=linkvalue(i,ROUGHNESS);
        if(formula==DW) p.roughness=roughness*length_scale/1000;else p.hw_coefficient=roughness;
        net.pipes.push_back(p);result.pipe_ids.push_back({i,id});net.nodes.at(from-1).starts.push_back(i);net.nodes.at(to-1).ends.push_back(i);
    }
    int quality=0,trace=0;api.check(api.qualtype(ph,&quality,&trace),"EN_getqualtype");
    if(quality!=0) net.warnings.push_back("EPANET water-quality analysis is configured but is not part of this hydraulic transient solver.");
    if(count(CURVECOUNT)>0) net.warnings.push_back(options.ptsnet_compatibility?
        "PTSNet compatibility: only three-point pump head curves are translated; efficiency/other curves do not enter this constant-speed hydraulic benchmark.":
        "INP includes data curves; all curve-using hydraulic devices are rejected by this importer, so no curve is translated.");
    api.check(api.openH(ph),"EN_openH");session.hydraulics=true;
    api.check(api.initH(ph,options.ptsnet_initial_advance?0:10),"EN_initH");
    if(options.ptsnet_initial_advance) {
        long step=0;api.check(api.nextH(ph,&step),"EN_nextH before first solve (explicit pinned PTSNet compatibility)");
        net.warnings.push_back("Pinned PTSNet initial API order reproduced: EN_initH(0), EN_nextH, EN_runH, EN_nextH. The second advance is the upstream while-condition evaluation before leaving period=0. This is not ordinary t=0 or a normal EPS run; hydraulic_time_s is the last solve time, before the second advance.");
    }
    long time=-1;api.check(api.runH(ph,&time),"EN_runH");
    require(options.ptsnet_initial_advance||time==0,"expected initial hydraulic snapshot at t=0");
    if(options.ptsnet_initial_advance) {long step=0;api.check(api.nextH(ph,&step),"EN_nextH after solve (pinned PTSNet loop exit)");}
    result.hydraulic_time=time;
    for(int i=1;i<=nn;++i) {
        const double head=nodevalue(i,HEAD)*length_scale,demand=nodevalue(i,DEMAND)*q_scale;
        result.node_heads_m.push_back(head);result.node_demands_m3s.push_back(demand);
        auto& n=net.nodes[i-1];n.initial_head=head;
        if(n.kind==NodeKind::Reservoir) n.reservoir_head=head;
        else {
            n.demand=demand;
            if(options.ptsnet_compatibility) {
                require(demand>=0,"PTSNet sqrt-demand mode does not translate negative junction supply");
                require(demand==0||head>n.elevation,"positive pressure required to calibrate sqrt-demand coefficient");
                n.pressure_dependent_demand=true;
                n.demand_coefficient=demand==0?0:demand/std::sqrt(head-n.elevation);
            }
        }
    }
    for(std::size_t j=0;j<net.pipes.size();++j) {
        auto& p=net.pipes[j];const int i=p.id;
        require(linkvalue(i,STATUS)==1,"pipe changed to a closed status in the initial hydraulic solution");
        p.initial_flow=linkvalue(i,FLOW)*q_scale;
        result.toolkit_pipe_flows_m3s.push_back(p.initial_flow);
        p.initial_head_start=result.node_heads_m[p.start_node-1];p.initial_head_end=result.node_heads_m[p.end_node-1];
        if(options.ptsnet_compatibility&&std::abs(p.initial_flow)<1e-6) {
            std::ostringstream note;note<<std::setprecision(17);
            if(options.require_initial_equilibrium) {
                note<<"Steady snapshot near-zero-flow pipe '"<<result.pipe_ids[j].original_id<<"': raw toolkit Q="<<p.initial_flow<<" m3/s retained, Darcy f=0.035. Signed momentum residual must pass the steady-state audit.";
            } else {
                note<<"Pinned PTSNet low-flow normalization: pipe '"<<result.pipe_ids[j].original_id<<"', toolkit Q="<<p.initial_flow<<" m3/s becomes transient Q=0, Darcy f=0.035 (upstream TOL=1e-6 m3/s). Raw snapshot retained in metadata; heads unchanged.";
                p.initial_flow=0;
            }
            net.warnings.push_back(note.str());p.friction_flag=.035;continue;
        }
        require(std::abs(p.initial_flow)>1e-14,"pipe '"+result.pipe_ids[j].original_id+"' has zero initial flow; its frozen initial-loss Darcy coefficient is undefined");
        const double u=p.initial_flow/p.area();
        p.friction_flag=(p.initial_head_start-p.initial_head_end)*2*net.options.gravity*p.diameter/(p.length*u*std::abs(u));
        if(options.ptsnet_compatibility&&!options.require_initial_equilibrium&&p.friction_flag<0) {
            net.warnings.push_back("Pinned PTSNet absolute EN_HEADLOSS convention: pipe '"+result.pipe_ids[j].original_id+"' has head difference opposing its supplied flow after the upstream initialization sequence. Its friction uses abs(head difference), while H/Q stay as supplied. This is a nonequilibrium transient start, not a steady preservation check.");
            p.friction_flag=-p.friction_flag;
        }
        require(std::isfinite(p.friction_flag)&&p.friction_flag>=-1e-10,"pipe '"+result.pipe_ids[j].original_id+"' initial headloss and flow have inconsistent signs");
        p.friction_flag=std::max(0.0,p.friction_flag);
    }
    for(const auto& id:result.pump_ids) {
        ConstantSpeedPump p;p.id=id.internal_id;p.non_return=true;p.allow_negative_head_extrapolation=true;
        api.check(api.linknodes(ph,p.id,&p.upstream_node,&p.downstream_node),"EN_getlinknodes(pump)");
        require(linkvalue(p.id,STATUS)==1,"closed pump not supported in benchmark mode");
        p.initial_flow=linkvalue(p.id,FLOW)*q_scale;
        const double gain=result.node_heads_m[p.downstream_node-1]-result.node_heads_m[p.upstream_node-1];
        require(p.initial_flow>0&&gain>0,"constant-speed pump requires forward flow and positive head gain");
        int curve=0,n=0;api.check(api.headcurve(ph,p.id,&curve),"EN_getheadcurveindex");
        require(curve>0,"power pumps are not supported in PTSNet benchmark mode");
        api.check(api.curvelen(ph,curve,&n),"EN_getcurvelen");
        require(n==3,"PTSNet benchmark importer currently requires a three-point head curve");
        std::array<std::pair<double,double>,3> points;
        for(int j=0;j<3;++j) {double q=0,h=0;api.check(api.curvevalue(ph,curve,j+1,&q,&h),"EN_getcurvevalue");points[j]={q*q_scale,h*length_scale};}
        // Match the pinned PTSNet initialization: replace the final curve point
        // with the actual EPANET operating point, then fit a quadratic.
        points[2]={p.initial_flow,gain};std::sort(points.begin(),points.end());
        const double x0=points[0].first,x1=points[1].first,x2=points[2].first;
        const double y0=points[0].second,y1=points[1].second,y2=points[2].second;
        require(x1-x0>1e-12&&x2-x1>1e-12,"pump operating-point refit has repeated abscissae");
        p.head_a2=((y2-y1)/(x2-x1)-(y1-y0)/(x1-x0))/(x2-x0);
        p.head_a1=(y1-y0)/(x1-x0)-p.head_a2*(x1+x0);
        p.head_a0=y0-p.head_a1*x0-p.head_a2*x0*x0;
        net.constant_speed_pumps.push_back(p);
        net.warnings.push_back("Pinned PTSNet pump '"+id.original_id+"': positive-flow quadratic extrapolation may give negative head gain; explicitly retained for numerical reproduction only. This is not a validated four-quadrant or pump power model.");
    }
    for(const auto& id:result.valve_ids) {
        ResistanceValve v;v.id=id.internal_id;
        api.check(api.linknodes(ph,v.id,&v.upstream_node,&v.downstream_node),"EN_getlinknodes(valve)");
        require(linkvalue(v.id,STATUS)==1,"TCV must remain explicitly Open in the initial hydraulic solution");
        v.initial_flow=linkvalue(v.id,FLOW)*q_scale;
        const double loss=result.node_heads_m[v.upstream_node-1]-result.node_heads_m[v.downstream_node-1];
        require(std::abs(v.initial_flow)>1e-14,"stagnant TCV resistance calibration is unsupported");
        v.resistance=loss/(v.initial_flow*std::abs(v.initial_flow));
        require(std::isfinite(v.resistance)&&v.resistance>=0,"TCV headloss and signed flow are inconsistent");
        net.resistance_valves.push_back(v);
    }
    api.check(api.statistic(ph,1,&result.relative_error),"EN_getstatistic(relative error)");
    api.check(api.statistic(ph,2,&result.max_head_error_m),"EN_getstatistic(head error)");result.max_head_error_m*=length_scale;
    api.check(api.statistic(ph,3,&result.max_flow_change_m3s),"EN_getstatistic(flow change)");result.max_flow_change_m3s*=q_scale;
    for(const auto& n:net.nodes) if(n.kind==NodeKind::Junction) {
        double residual=n.demand;
        for(const auto& p:net.pipes) {if(p.start_node==n.id)residual+=p.initial_flow;if(p.end_node==n.id)residual-=p.initial_flow;}
        for(const auto& p:net.constant_speed_pumps) {if(p.upstream_node==n.id)residual+=p.initial_flow;if(p.downstream_node==n.id)residual-=p.initial_flow;}
        for(const auto& v:net.resistance_valves) {if(v.upstream_node==n.id)residual+=v.initial_flow;if(v.downstream_node==n.id)residual-=v.initial_flow;}
        result.max_junction_balance_m3s=std::max(result.max_junction_balance_m3s,std::abs(residual));
    }
    for(const auto& p:net.pipes) {
        const double velocity=p.initial_flow/p.area();
        const double loss=p.friction_flag*p.length*velocity*std::abs(velocity)/(2*net.options.gravity*p.diameter);
        result.max_pipe_momentum_head_residual_m=std::max(result.max_pipe_momentum_head_residual_m,
            std::abs(p.initial_head_start-p.initial_head_end-loss));
    }
    for(const auto& p:net.constant_speed_pumps) {
        const double gain=p.head_a0+p.initial_flow*(p.head_a1+p.head_a2*p.initial_flow);
        result.max_device_head_residual_m=std::max(result.max_device_head_residual_m,
            std::abs(result.node_heads_m[p.downstream_node-1]-result.node_heads_m[p.upstream_node-1]-gain));
    }
    for(const auto& v:net.resistance_valves)
        result.max_device_head_residual_m=std::max(result.max_device_head_residual_m,
            std::abs(result.node_heads_m[v.upstream_node-1]-result.node_heads_m[v.downstream_node-1]
                     -v.resistance*v.initial_flow*std::abs(v.initial_flow)));
    if(options.require_initial_equilibrium) {
        require(time==0,"steady initial state was not solved at t=0");
        require(result.max_pipe_momentum_head_residual_m<=1e-6,"initial pipe momentum head residual exceeds 1e-6 m");
        require(result.max_device_head_residual_m<=1e-6,"initial device head residual exceeds 1e-6 m");
        require(result.max_junction_balance_m3s<=1e-7,"initial junction balance exceeds 1e-7 m3/s");
        result.initial_equilibrium_checked=true;
        net.warnings.push_back("Steady initial-state audit passed: ordinary EN_initH(10), EN_runH at t=0, no EN_nextH and no transient steady re-solve; raw toolkit heads and flows retained. Signed pipe/device head residual <=1e-6 m and junction balance <=1e-7 m3/s. Dynamic no-event preservation still requires verification.");
    }
    if(options.ptsnet_compatibility) {
        // Preserve the official hydraulic snapshot, including its finite solver
        // residual. This tolerance is for input acceptance only, never Newton.
        net.options.initial_continuity_tolerance=std::max(net.options.initial_continuity_tolerance,1.01*result.max_junction_balance_m3s);
        std::ostringstream note;note<<std::setprecision(17)<<"Source EPANET junction residual retained: "<<result.max_junction_balance_m3s<<" m3/s; initial-only acceptance tolerance="<<net.options.initial_continuity_tolerance<<" m3/s. Transient residual tolerance is unchanged.";
        net.warnings.push_back(note.str());
    }
    net.warnings.push_back("Selected EPANET snapshot heads and actual demands are retained. Raw pipe flows are recorded alongside transient flows; only explicit PTSNet low-flow normalization can change them. Transient friction is frozen initial-loss Darcy, except documented benchmark low-flow fallback; no new steady solve.");
    if(options.ptsnet_compatibility) net.warnings.push_back("Explicit PTSNet benchmark mode: tank heads frozen at the selected snapshot (no tank level evolution); sqrt-pressure demands; constant-speed pump quadratic refitted through EPANET operating point; open TCV resistance calibrated to its signed flow/headloss. Not general EPANET control semantics.");
    if(formula==HW) net.warnings.push_back("Explicit H-W approximation: the initial headloss is matched by fixed Darcy f; the H-W Q^1.852 law is not retained during a transient.");
    else net.warnings.push_back("D-W initialization retains physical roughness, but freezes the initial effective Darcy coefficient; selecting a changing-Re friction law requires a separate initial-equilibrium check.");
    net.warnings.push_back("Reservoir INP elevation is hydraulic head, not pipe-port ground elevation. Reservoir port elevation defaults to 0 m; supply the physical elevation profile before interpreting vapor limits.");
    validate_network(net);
    api.check(api.closeH(ph),"EN_closeH");session.hydraulics=false;api.check(api.close(ph),"EN_close");session.opened=false;
    result.toolkit_report=read_text(report);
    require(fingerprint(inp)==result.source_fingerprint,"input changed while the initial snapshot was being computed");
    return result;
}

void EpanetImportResult::write_metadata(const fs::path& directory) const {
    fs::create_directories(directory);
    auto open=[&](const char* name){std::ofstream s(directory/name);s.imbue(std::locale::classic());require(bool(s),"cannot write "+(directory/name).string());s<<std::setprecision(17);return s;};
    auto meta=open("epanet_metadata.txt");
    meta<<"source_input="<<source_input.string()<<"\nsource_fingerprint="<<source_fingerprint<<"\ntoolkit_library="<<toolkit_library.string()
        <<"\ntoolkit_version="<<toolkit_version<<"\nsource_flow_units="<<source_flow_units<<"\nsource_headloss="<<headloss_formula
        <<"\nhydraulic_time_s="<<hydraulic_time<<"\nrelative_error="<<relative_error<<"\nmax_head_error_m="<<max_head_error_m
        <<"\nmax_flow_change_m3s="<<max_flow_change_m3s<<"\nmax_junction_balance_m3s="<<max_junction_balance_m3s<<'\n';
    meta<<"initial_equilibrium_checked="<<initial_equilibrium_checked
        <<"\nmax_pipe_momentum_head_residual_m="<<max_pipe_momentum_head_residual_m
        <<"\nmax_device_head_residual_m="<<max_device_head_residual_m<<'\n';
    for(const auto& warning:network.warnings) meta<<"note="<<warning<<'\n';
    auto ids=open("epanet_ids.csv");ids<<"kind,internal_id,epanet_id\n";
    for(const auto& n:node_ids) ids<<"node,"<<n.internal_id<<','<<csv(n.original_id)<<'\n';
    for(const auto& p:pipe_ids) ids<<"pipe,"<<p.internal_id<<','<<csv(p.original_id)<<'\n';
    for(const auto& p:pump_ids) ids<<"pump,"<<p.internal_id<<','<<csv(p.original_id)<<'\n';
    for(const auto& v:valve_ids) ids<<"valve,"<<v.internal_id<<','<<csv(v.original_id)<<'\n';
    auto nodes=open("epanet_initial_nodes.csv");nodes<<"internal_id,epanet_id,elevation_m,head_m,toolkit_actual_demand_m3s\n";
    for(std::size_t i=0;i<network.nodes.size();++i) nodes<<network.nodes[i].id<<','<<csv(node_ids[i].original_id)<<','<<network.nodes[i].elevation<<','<<node_heads_m[i]<<','<<node_demands_m3s[i]<<'\n';
    auto pipes=open("epanet_initial_pipes.csv");pipes<<"internal_id,epanet_id,start_node,end_node,length_m,diameter_m,roughness_m,head_start_m,head_end_m,flow_m3s,initial_effective_darcy_f,wave_speed_m_s\n";
    for(std::size_t i=0;i<network.pipes.size();++i) {const auto& p=network.pipes[i];pipes<<p.id<<','<<csv(pipe_ids[i].original_id)<<','<<p.start_node<<','<<p.end_node<<','<<p.length<<','<<p.diameter<<','<<p.roughness<<','<<p.initial_head_start<<','<<p.initial_head_end<<','<<p.initial_flow<<','<<p.friction_flag<<','<<p.wave_speed<<'\n';}
    auto devices=open("epanet_initial_devices.csv");devices<<"kind,internal_id,epanet_id,start_node,end_node,flow_m3s,head_a0,head_a1,head_a2,resistance_s2_m5\n";
    for(std::size_t i=0;i<network.constant_speed_pumps.size();++i) {const auto& p=network.constant_speed_pumps[i];devices<<"pump,"<<p.id<<','<<csv(pump_ids[i].original_id)<<','<<p.upstream_node<<','<<p.downstream_node<<','<<p.initial_flow<<','<<p.head_a0<<','<<p.head_a1<<','<<p.head_a2<<",0\n";}
    for(std::size_t i=0;i<network.resistance_valves.size();++i) {const auto& v=network.resistance_valves[i];devices<<"valve,"<<v.id<<','<<csv(valve_ids[i].original_id)<<','<<v.upstream_node<<','<<v.downstream_node<<','<<v.initial_flow<<",0,0,0,"<<v.resistance<<'\n';}
    auto normalization=open("epanet_pipe_flow_normalization.csv");normalization<<"internal_id,epanet_id,raw_toolkit_flow_m3s,transient_initial_flow_m3s,change_m3s\n";
    for(std::size_t i=0;i<network.pipes.size();++i) normalization<<network.pipes[i].id<<','<<csv(pipe_ids[i].original_id)<<','<<toolkit_pipe_flows_m3s.at(i)<<','<<network.pipes[i].initial_flow<<','<<network.pipes[i].initial_flow-toolkit_pipe_flows_m3s.at(i)<<'\n';
    auto report=open("epanet_toolkit.rpt");report<<toolkit_report;
    for(auto* out:{&meta,&ids,&nodes,&pipes,&devices,&normalization,&report}) {out->flush();require(bool(*out),"snapshot metadata write failure");}
}
}
