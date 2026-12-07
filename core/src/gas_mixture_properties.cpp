#include "v50/gas_mixture_properties.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace v50::gas {
namespace {
void req(bool ok,const char* msg){if(!ok)throw std::runtime_error(std::string("mixture EOS: ")+msg);}
bool pos(double x){return std::isfinite(x)&&x>0;}
void fraction(double x){req(std::isfinite(x)&&x>=0&&x<=1,"fraction outside [0,1]");}
}
MixtureIsothermalEOS MixtureIsothermalEOS::ideal(EosMetadata m,double mb,double mh,double r){
    req(pos(m.temperature_k)&&pos(mb)&&pos(mh)&&pos(r),"invalid ideal mixture metadata");
    req(!m.identifier.empty()&&!m.provider.empty()&&!m.provenance.empty(),"explicit ideal mixture provenance required");
    MixtureIsothermalEOS e;e.metadata_=std::move(m);e.ideal_=true;e.mb_=mb;e.mh_=mh;e.rt_=r*e.metadata_.temperature_k;req(pos(e.rt_),"unresolved R T");return e;
}
MixtureIsothermalEOS MixtureIsothermalEOS::tabulated(EosMetadata m,double mb,double mh,std::vector<double> y,std::vector<double> p,std::vector<std::vector<double>> rho){
    req(pos(mb)&&pos(mh)&&!y.empty()&&y.size()==rho.size(),"invalid mixture table dimensions or molar masses");
    MixtureIsothermalEOS e;e.metadata_=std::move(m);e.mb_=mb;e.mh_=mh;e.y_=std::move(y);
    for(std::size_t j=0;j<e.y_.size();++j){fraction(e.y_[j]);req(j==0||e.y_[j]>e.y_[j-1],"y grid must strictly increase");
        auto meta=e.metadata_;meta.molar_mass_kg_mol=(1-e.y_[j])*mb+e.y_[j]*mh;
        e.planes_.push_back(IsothermalEOS::tabulated(std::move(meta),p,std::move(rho[j])));}
    return e;
}
std::size_t MixtureIsothermalEOS::bracket(double y)const{
    fraction(y);req(y>=y_min()&&y<=y_max(),"composition outside table; extrapolation forbidden");
    if(y_.size()==1)return 0;
    return std::min(static_cast<std::size_t>(std::upper_bound(y_.begin(),y_.end(),y)-y_.begin()-1),y_.size()-2);
}
EosPoint MixtureIsothermalEOS::evaluate(double p,double y)const{
    fraction(y);req(pos(p),"absolute pressure must be positive");
    if(ideal_){double chi=((1-y)*mb_+y*mh_)/rt_;req(pos(p*chi)&&pos(chi)&&pos(1/chi),"unresolved ideal density or susceptibility");return {p*chi,chi,1/chi};}
    const auto j=bracket(y);const auto a=planes_[j].evaluate(p);if(y_.size()==1)return a;
    const auto b=planes_[j+1].evaluate(p);const double w=(y-y_[j])/(y_[j+1]-y_[j]);
    const double chi=(1-w)*a.drho_dp+w*b.drho_dp;return {(1-w)*a.density+w*b.density,chi,1/chi};
}
double MixtureIsothermalEOS::density_change(double p0,double p1,double y)const{
    if(ideal_){evaluate(p0,y);return (p1-p0)*evaluate(p1,y).drho_dp;}
    const auto j=bracket(y);const double a=planes_[j].density_change(p0,p1);if(y_.size()==1)return a;
    const double w=(y-y_[j])/(y_[j+1]-y_[j]);return (1-w)*a+w*planes_[j+1].density_change(p0,p1);
}
double MixtureIsothermalEOS::mass_fraction(double y)const{fraction(y);return y*mh_/((1-y)*mb_+y*mh_);}
double MixtureIsothermalEOS::mole_fraction(double w)const{fraction(w);double a=w/mh_;return a/(a+(1-w)/mb_);}
double MixtureIsothermalEOS::pressure_min()const{return ideal_?0:planes_.front().pressure_min();}
double MixtureIsothermalEOS::pressure_max()const{return ideal_?std::numeric_limits<double>::infinity():planes_.front().pressure_max();}
}
