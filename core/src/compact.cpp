#include "v50/compact.hpp"
#include "v50/prc.hpp"
#include <Eigen/SparseLU>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <unordered_map>

namespace v50 {
namespace {
using Vector=Eigen::VectorXd;
using Matrix=Eigen::MatrixXd;
using Sparse=Eigen::SparseMatrix<double>;
using Triplet=Eigen::Triplet<double>;
using Clock=std::chrono::steady_clock;
double seconds(Clock::time_point a) {return std::chrono::duration<double>(Clock::now()-a).count();}
void require(bool ok,const std::string& message) {if(!ok) throw std::runtime_error("Compact iMOC: "+message);}
constexpr double tolerance=2e-11;
struct Factorization {
    Eigen::SparseLU<Sparse> lu;
    std::vector<int> outer,inner;
    bool ready=false;
    void factor(const Sparse& j,const char* context) {
        std::vector<int> o(j.outerIndexPtr(),j.outerIndexPtr()+j.outerSize()+1);
        std::vector<int> i(j.innerIndexPtr(),j.innerIndexPtr()+j.nonZeros());
        if(!ready||o!=outer||i!=inner) {lu.analyzePattern(j);outer=std::move(o);inner=std::move(i);ready=true;}
        lu.factorize(j);
        require(lu.info()==Eigen::Success,std::string(context)+" Jacobian is singular; no regularization applied");
    }
};
using Coefficients=std::map<int,double>;
void add_coefficients(Coefficients& dst,const Coefficients& src,double factor) {
    for(const auto& item:src) {auto& v=dst[item.first];v+=factor*item.second;if(v==0) dst.erase(item.first);}
}
}

struct CompactSolver::Impl {
    struct Head {int variable=-1,node=-1;double prescribed=0,elevation=0;};
    struct Cell {int left=0,right=0,ql=0,qr=0;double inv_chi_dx=0,beta_dx=0,gamma=0,volume=0;};
    struct Edge {int up=0,down=0,variable=0,index=0;bool pump=false;double hscale=1,qscale=1;};
    // H = constant + sum coefficient[cell] * (cell-average H) + sign*z.
    struct HeadMap {double constant=0,sign=0;int root=-1;Coefficients coefficients;};
    std::vector<Head> heads;
    std::vector<Cell> cells;
    std::vector<Edge> edges;
    std::vector<std::vector<int>> pipe_heads,pipe_flows,pipe_cells;
    std::vector<HeadMap> head_maps;
    std::vector<Coefficients> hidden;
    std::vector<int> node_row,z_variable;
    std::vector<double> node_scale,hidden_scale;
    std::vector<int> selected;
    Sparse mass,hidden_jacobian,nullspace;
    Vector value,variable_scale,row_scale,z_scale;
    int differential_rows=0,boundary_rows=0;
    Factorization stage_factor,endpoint_factor;
    struct PipeBlock {
        std::vector<int> rows,columns,boundary_rows,boundary_columns;
        std::vector<int> row_slot,column_slot;
        std::vector<Triplet> entries;
        Sparse a;
        Matrix b,c,solution;
        Factorization factor;
    };
    struct LinearCounters {
        std::size_t local_factors=0,global_factors=0;
        double partition=0,local=0,global=0,recovery=0;
    };
    std::vector<std::unique_ptr<PipeBlock>> pipe_blocks;
    std::vector<int> row_owner,row_local,column_owner,column_local;
    std::vector<int> global_rows,global_columns;

    void build_condensation(int ns) {
        const int nx=static_cast<int>(value.size()),total=nx*ns;
        row_owner.assign(total,-2);row_local.assign(total,-1);
        column_owner.assign(total,-2);column_local.assign(total,-1);
        // Global variables are shared network heads and separate device Q.
        // A pipe's two endpoint Q remain distinct, pipe-owned local variables.
        for(int st=0;st<ns;++st) {
            for(const auto& h:heads) if(h.node>=0&&h.variable>=0) {
                const int index=st*nx+h.variable;column_owner[index]=-1;column_local[index]=static_cast<int>(global_columns.size());global_columns.push_back(index);
            }
            for(const auto& e:edges) {
                const int index=st*nx+e.variable;column_owner[index]=-1;column_local[index]=static_cast<int>(global_columns.size());global_columns.push_back(index);
            }
            for(int b=0;b<boundary_rows;++b) {
                const int index=st*nx+differential_rows+b;row_owner[index]=-1;row_local[index]=static_cast<int>(global_rows.size());global_rows.push_back(index);
            }
        }
        require(global_rows.size()==global_columns.size(),"Schur global equation count mismatch");
        for(std::size_t p=0;p<pipe_cells.size();++p) {
            auto block=std::make_unique<PipeBlock>();
            for(int st=0;st<ns;++st) {
                for(int cell:pipe_cells[p]) for(int equation=0;equation<2;++equation) {
                    const int index=st*nx+2*cell+equation;row_owner[index]=static_cast<int>(p);row_local[index]=static_cast<int>(block->rows.size());block->rows.push_back(index);
                }
                for(std::size_t j=1;j+1<pipe_heads[p].size();++j) {
                    const int index=st*nx+heads[pipe_heads[p][j]].variable;column_owner[index]=static_cast<int>(p);column_local[index]=static_cast<int>(block->columns.size());block->columns.push_back(index);
                }
                for(int q:pipe_flows[p]) {
                    const int index=st*nx+q;column_owner[index]=static_cast<int>(p);column_local[index]=static_cast<int>(block->columns.size());block->columns.push_back(index);
                }
                for(int h:{pipe_heads[p].front(),pipe_heads[p].back()}) {
                    if(heads[h].variable>=0) block->boundary_columns.push_back(column_local[st*nx+heads[h].variable]);
                    if(node_row[h]>=0) block->boundary_rows.push_back(st*boundary_rows+node_row[h]);
                }
            }
            require(block->rows.size()==block->columns.size(),"Schur pipe block is not square");
            auto unique=[](std::vector<int>& v) {std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());};
            unique(block->boundary_rows);unique(block->boundary_columns);
            block->row_slot.assign(global_rows.size(),-1);block->column_slot.assign(global_columns.size(),-1);
            for(std::size_t i=0;i<block->boundary_rows.size();++i) block->row_slot[block->boundary_rows[i]]=static_cast<int>(i);
            for(std::size_t i=0;i<block->boundary_columns.size();++i) block->column_slot[block->boundary_columns[i]]=static_cast<int>(i);
            const int n=static_cast<int>(block->rows.size());block->a.resize(n,n);
            block->b=Matrix::Zero(n,block->boundary_columns.size());block->c=Matrix::Zero(block->boundary_rows.size(),n);
            pipe_blocks.push_back(std::move(block));
        }
        require(std::none_of(row_owner.begin(),row_owner.end(),[](int owner){return owner==-2;})&&
                std::none_of(column_owner.begin(),column_owner.end(),[](int owner){return owner==-2;}),"incomplete Schur partition");
    }

    Vector condensed_solve(const Sparse& jac,const Vector& residual,LinearCounters& counters) {
        const auto partition_start=Clock::now();const int ng=static_cast<int>(global_rows.size());
        Vector boundary_rhs(ng);for(int i=0;i<ng;++i) boundary_rhs[i]=-residual[global_rows[i]];
        std::vector<Triplet> schur_entries;
        for(auto& ptr:pipe_blocks) {ptr->entries.clear();ptr->b.setZero();ptr->c.setZero();}
        // Exact partition of the already assembled, scaled full Newton J.
        // No equation combinations, source approximations or new tolerances.
        for(int column=0;column<jac.outerSize();++column) for(Sparse::InnerIterator e(jac,column);e;++e) {
            const int ro=row_owner[e.row()],co=column_owner[e.col()];
            const int r=row_local[e.row()],c=column_local[e.col()];
            if(ro<0&&co<0) schur_entries.emplace_back(r,c,e.value());
            else if(ro>=0&&co==ro) pipe_blocks[ro]->entries.emplace_back(r,c,e.value());
            else if(ro>=0&&co<0) {
                auto& block=*pipe_blocks[ro];const int slot=block.column_slot[c];require(slot>=0,"unexpected pipe-to-global coupling");block.b(r,slot)+=e.value();
            } else if(ro<0&&co>=0) {
                auto& block=*pipe_blocks[co];const int slot=block.row_slot[r];require(slot>=0,"unexpected global-to-pipe coupling");block.c(slot,c)+=e.value();
            } else require(false,"direct coupling between distinct pipe interiors");
        }
        counters.partition+=seconds(partition_start);
        const auto local_start=Clock::now();
        for(auto& ptr:pipe_blocks) {
            auto& block=*ptr;const int n=static_cast<int>(block.rows.size()),nb=static_cast<int>(block.boundary_columns.size());
            block.a.setFromTriplets(block.entries.begin(),block.entries.end());block.a.makeCompressed();
            block.factor.factor(block.a,"pipe stage block");++counters.local_factors;
            Matrix rhs(n,1+nb);for(int i=0;i<n;++i) rhs(i,0)=-residual[block.rows[i]];
            if(nb) rhs.rightCols(nb)=block.b;
            // Pivoted LU solves b and the thin boundary columns together;
            // neither a dense nor sparse inverse of A is formed.
            block.solution=block.factor.lu.solve(rhs);
            require(block.factor.lu.info()==Eigen::Success&&block.solution.allFinite(),"pipe multiple-RHS solve failed");
            const Matrix update=block.c*block.solution;
            for(std::size_t r=0;r<block.boundary_rows.size();++r) {
                boundary_rhs[block.boundary_rows[r]]-=update(r,0);
                for(int c=0;c<nb;++c) schur_entries.emplace_back(block.boundary_rows[r],block.boundary_columns[c],-update(r,1+c));
            }
        }
        counters.local+=seconds(local_start);
        const auto global_start=Clock::now();Vector boundary_change(ng);
        if(ng) {
            Sparse schur(ng,ng);schur.setFromTriplets(schur_entries.begin(),schur_entries.end());schur.makeCompressed();
            stage_factor.factor(schur,"condensed global stage");++counters.global_factors;
            boundary_change=stage_factor.lu.solve(boundary_rhs);
            require(stage_factor.lu.info()==Eigen::Success&&boundary_change.allFinite(),"condensed global stage solve failed");
        }
        counters.global+=seconds(global_start);
        const auto recovery_start=Clock::now();Vector change(residual.size());
        for(int i=0;i<ng;++i) change[global_columns[i]]=boundary_change[i];
        for(const auto& ptr:pipe_blocks) {
            const auto& block=*ptr;Vector local=block.solution.col(0);
            for(std::size_t j=0;j<block.boundary_columns.size();++j) local-=block.solution.col(1+j)*boundary_change[block.boundary_columns[j]];
            for(std::size_t i=0;i<block.columns.size();++i) change[block.columns[i]]=local[i];
        }
        counters.recovery+=seconds(recovery_start);return change;
    }

    double head(const Vector& x,int h) const {return heads[h].variable<0?heads[h].prescribed:x[heads[h].variable];}
    Vector mass_value(const Vector& x) const {
        Vector result=mass*x;
        for(std::size_t i=0;i<cells.size();++i) {
            const auto& c=cells[i];
            if(heads[c.left].variable<0) result[2*i]+=.5*heads[c.left].prescribed;
            if(heads[c.right].variable<0) result[2*i]+=.5*heads[c.right].prescribed;
        }
        return result;
    }
    void rhs(const Vector& x,Vector& f,std::vector<Triplet>* jac=nullptr) const {
        f.resize(differential_rows);
        auto add=[&](int r,int c,double a) {if(jac&&c>=0) jac->emplace_back(r,c,a);};
        for(std::size_t i=0;i<cells.size();++i) {
            const auto& c=cells[i];const double ql=x[c.ql],qr=x[c.qr];const int r=static_cast<int>(2*i);
            f[r]=-c.inv_chi_dx*(qr-ql);
            f[r+1]=-c.beta_dx*(head(x,c.right)-head(x,c.left))-.5*c.gamma*(ql*std::abs(ql)+qr*std::abs(qr));
            add(r,c.ql,c.inv_chi_dx);add(r,c.qr,-c.inv_chi_dx);
            add(r+1,heads[c.left].variable,c.beta_dx);add(r+1,heads[c.right].variable,-c.beta_dx);
            add(r+1,c.ql,-c.gamma*std::abs(ql));add(r+1,c.qr,-c.gamma*std::abs(qr));
        }
    }
    void boundary(const Network& net,const Vector& x,double time,Vector& g,std::vector<Triplet>* jac=nullptr) const {
        g.setZero(boundary_rows);
        auto add=[&](int r,int c,double a) {if(jac&&r>=0&&c>=0) jac->emplace_back(r,c,a);};
        for(std::size_t i=0;i<net.nodes.size();++i) if(node_row[i]>=0) {
            const auto& n=net.nodes[i];const double h=head(x,static_cast<int>(i));
            g[node_row[i]]=n.demand_at(time,h)/node_scale[i];
            if(n.pressure_dependent_demand&&h>n.elevation)
                add(node_row[i],heads[i].variable,.5*n.demand_coefficient*n.demand_ramp.factor(time)/(std::sqrt(h-n.elevation)*node_scale[i]));
        }
        auto flow=[&](int n,int q,double sign) {
            if(node_row[n]>=0) {g[node_row[n]]+=sign*x[q]/node_scale[n];add(node_row[n],q,sign/node_scale[n]);}
        };
        for(std::size_t k=0;k<pipe_heads.size();++k) {
            flow(pipe_heads[k].front(),pipe_flows[k].front(),1);
            flow(pipe_heads[k].back(),pipe_flows[k].back(),-1);
        }
        const int first=boundary_rows-static_cast<int>(edges.size());
        for(std::size_t k=0;k<edges.size();++k) {
            const auto& e=edges[k];flow(e.up,e.variable,1);flow(e.down,e.variable,-1);
            const double hu=head(x,e.up),hd=head(x,e.down),q=x[e.variable];const int row=first+static_cast<int>(k);
            if(e.pump) {
                const auto& p=net.constant_speed_pumps[e.index];const double slack=hd-hu-p.head_a0-q*(p.head_a1+p.head_a2*q);
                const bool closed=p.non_return&&q/e.qscale<=slack/e.hscale;
                if(closed) {g[row]=q/e.qscale;add(row,e.variable,1/e.qscale);}
                else {
                    g[row]=slack/e.hscale;add(row,heads[e.up].variable,-1/e.hscale);add(row,heads[e.down].variable,1/e.hscale);
                    add(row,e.variable,-(p.head_a1+2*p.head_a2*q)/e.hscale);
                }
            } else {
                const auto& v=net.resistance_valves[e.index];const double kappa=v.conductance_at(time);
                require(std::isfinite(kappa)&&kappa>=0,"invalid valve conductance");
                if(kappa==0) {g[row]=q/e.qscale;add(row,e.variable,1/e.qscale);}
                else {
                    const double denominator=std::max(kappa*kappa*e.hscale,v.resistance*e.qscale*e.qscale);
                    g[row]=(kappa*kappa*(hu-hd)-v.resistance*q*std::abs(q))/denominator;
                    add(row,heads[e.up].variable,kappa*kappa/denominator);add(row,heads[e.down].variable,-kappa*kappa/denominator);
                    add(row,e.variable,-2*v.resistance*std::abs(q)/denominator);
                }
            }
        }
    }
    void check_branch(const Network& net,const Vector& x,double time) const {
        require(x.allFinite(),"non-finite state");
        for(std::size_t h=0;h<heads.size();++h)
            require(net.options.allow_subvapor||head(x,static_cast<int>(h))>=heads[h].elevation+net.options.vapor_head-1e-8,
                    "pressure crosses vapor pressure; single-phase state rejected");
        for(const auto& e:edges) if(e.pump) {
            const auto& p=net.constant_speed_pumps[e.index];const double q=x[e.variable];
            const double gain=p.head_a0+q*(p.head_a1+p.head_a2*q),slack=head(x,e.down)-head(x,e.up)-gain;
            const double qt=1e-11+1e-9*e.qscale,ht=1e-8+1e-9*e.hscale;
            require(q>=-qt,"pump reverses outside supported forward branch");
            if(q>qt) require(p.head_a1+2*p.head_a2*q<0,"open pump left locally decreasing forward branch");
            else if(p.non_return) require(p.head_a1<=0,"shutoff of a nonmonotone pump curve is ambiguous");
            require(p.allow_negative_head_extrapolation||gain>=-ht,"negative pump head needs explicit reference compatibility option");
            require(p.non_return?(slack>=-ht&&(q<=qt||std::abs(slack)<=ht)):std::abs(slack)<=ht,"pump law residual exceeds tolerance");
        } else {
            const auto& v=net.resistance_valves[e.index];const double k=v.conductance_at(time),q=x[e.variable];
            if(k==0) require(std::abs(q)<=1e-11+1e-9*e.qscale,"closed valve flow residual exceeds tolerance");
            else require(std::abs(head(x,e.up)-head(x,e.down)-v.resistance*q*std::abs(q)/(k*k))<=1e-8+1e-9*e.hscale,
                         "open valve head residual exceeds tolerance");
        }
    }
    double physical_boundary_merit(const Network& net,const Vector& x,double time) const {
        double result=0;
        for(const auto& e:edges) if(!e.pump) {
            const auto& v=net.resistance_valves[e.index];const double k=v.conductance_at(time);
            if(k>0) {
                const double q=x[e.variable];
                const double defect=std::abs(head(x,e.up)-head(x,e.down)-v.resistance*q*std::abs(q)/(k*k));
                if(!std::isfinite(defect)) return std::numeric_limits<double>::infinity();
                // The safely scaled quadratic equation can be tiny before
                // its pressure-head error is small near closure. Tighten only
                // Newton's stopping/merit test; keep J, equations, scales and
                // the physical acceptance gate identical in both backends.
                const double physical_tolerance=.5*(1e-8+1e-9*e.hscale);
                result=std::max(result,tolerance*defect/physical_tolerance);
            }
        }
        return result;
    }

    // Rank-revealing construction for the unsigned head-incidence average.
    // Reservoir roots have zero null amplitude. An odd cycle can eliminate
    // the alternating root of an unanchored component; a bipartite component
    // retains that coordinate and must be regularized by actual g, not by us.
    void build_recovery() {
        const int nh=static_cast<int>(heads.size()),nc=static_cast<int>(cells.size());
        std::vector<std::vector<int>> adjacency(nh);
        for(int e=0;e<nc;++e) {adjacency[cells[e].left].push_back(e);adjacency[cells[e].right].push_back(e);}
        std::vector<bool> seen(nh,false),tree(nc,false);std::vector<int> component(nh,-1);
        head_maps.resize(nh);int groups=0;
        for(int origin=0;origin<nh;++origin) if(!seen[origin]) {
            std::vector<int> members;std::queue<int> discover;discover.push(origin);seen[origin]=true;
            while(!discover.empty()) {const int h=discover.front();discover.pop();members.push_back(h);component[h]=groups;
                for(int e:adjacency[h]) {const int v=cells[e].left==h?cells[e].right:cells[e].left;
                    if(!seen[v]) {seen[v]=true;discover.push(v);}}
            }
            std::queue<int> queue;std::vector<bool> mapped(nh,false);bool anchored=false;
            for(int h:members) if(heads[h].variable<0) {queue.push(h);mapped[h]=true;head_maps[h].constant=heads[h].prescribed;anchored=true;}
            int root=-1;
            if(!anchored) {root=members.front();queue.push(root);mapped[root]=true;head_maps[root].sign=1;head_maps[root].root=root;}
            while(!queue.empty()) {
                const int h=queue.front();queue.pop();
                for(int e:adjacency[h]) {
                    const int v=cells[e].left==h?cells[e].right:cells[e].left;if(mapped[v]) continue;
                    mapped[v]=true;queue.push(v);tree[e]=true;selected.push_back(e);
                    head_maps[v]=head_maps[h];head_maps[v].constant*=-1;head_maps[v].sign*=-1;
                    for(auto& item:head_maps[v].coefficients) item.second*=-1;
                    head_maps[v].coefficients[e]+=2;
                }
            }
            if(!anchored) {
                int odd=-1;
                for(int h:members) for(int e:adjacency[h]) if(!tree[e]&&head_maps[cells[e].left].sign+head_maps[cells[e].right].sign!=0) {odd=e;break;}
                if(odd>=0) {
                    const auto& edge=cells[odd];const auto lhs=head_maps[edge.left],rhs=head_maps[edge.right];
                    const double s=lhs.sign+rhs.sign;Coefficients root_coeff;root_coeff[odd]=2/s;
                    add_coefficients(root_coeff,lhs.coefficients,-1/s);add_coefficients(root_coeff,rhs.coefficients,-1/s);
                    const double root_constant=-(lhs.constant+rhs.constant)/s;
                    for(int h:members) {auto& map=head_maps[h];map.constant+=map.sign*root_constant;
                        add_coefficients(map.coefficients,root_coeff,map.sign);map.sign=0;map.root=-1;}
                    tree[odd]=true;selected.push_back(odd);
                }
            }
            ++groups;
        }
        for(int e=0;e<nc;++e) if(!tree[e]) {
            Coefficients row;row[e]=1;add_coefficients(row,head_maps[cells[e].left].coefficients,-.5);
            add_coefficients(row,head_maps[cells[e].right].coefficients,-.5);
            require(head_maps[cells[e].left].sign+head_maps[cells[e].right].sign==0,"head-average rank construction failed");
            hidden.push_back(std::move(row));
        }
        std::unordered_map<int,int> roots;
        std::vector<Triplet> zz;
        for(int h=0;h<nh;++h) if(head_maps[h].root>=0) {
            const int root=head_maps[h].root;
            if(!roots.count(root)) {roots[root]=static_cast<int>(z_variable.size());z_variable.push_back(heads[root].variable);}
            zz.emplace_back(heads[h].variable,roots[root],head_maps[h].sign);
        }
        for(const auto& qq:pipe_flows) {
            const int z=static_cast<int>(z_variable.size());z_variable.push_back(qq.front());
            for(std::size_t j=0;j<qq.size();++j) zz.emplace_back(qq[j],z,j%2?-1:1);
        }
        for(const auto& e:edges) {const int z=static_cast<int>(z_variable.size());z_variable.push_back(e.variable);zz.emplace_back(e.variable,z,1);}
        nullspace.resize(value.size(),z_variable.size());nullspace.setFromTriplets(zz.begin(),zz.end());
        z_scale.resize(z_variable.size());for(std::size_t z=0;z<z_variable.size();++z) z_scale[z]=variable_scale[z_variable[z]];
        std::vector<Triplet> hh;
        for(std::size_t r=0;r<hidden.size();++r) {
            Coefficients coefficients;
            for(const auto& item:hidden[r]) {const auto& c=cells[item.first];coefficients[c.ql]+=item.second*c.inv_chi_dx;coefficients[c.qr]-=item.second*c.inv_chi_dx;}
            double scale=0;for(const auto& item:coefficients) scale+=std::abs(item.second)*variable_scale[item.first];
            scale=std::max(1e-8,scale);hidden_scale.push_back(scale);
            for(const auto& item:coefficients) if(item.second!=0) hh.emplace_back(static_cast<int>(r),item.first,item.second/scale);
        }
        hidden_jacobian.resize(hidden.size(),value.size());hidden_jacobian.setFromTriplets(hh.begin(),hh.end());
        require(boundary_rows+static_cast<int>(hidden.size())==nullspace.cols(),"inconsistent descriptor rank count");
    }
    Vector recovery_offset(const Vector& target) const {
        Vector x=Vector::Zero(value.size());
        for(std::size_t h=0;h<heads.size();++h) if(heads[h].variable>=0) {
            double v=head_maps[h].constant;for(const auto& item:head_maps[h].coefficients) v+=item.second*target[2*item.first];
            x[heads[h].variable]=v;
        }
        for(std::size_t p=0;p<pipe_flows.size();++p) {
            const auto& qq=pipe_flows[p];const auto& cc=pipe_cells[p];
            for(std::size_t j=1;j<qq.size();++j) x[qq[j]]=2*target[2*cc[j-1]+1]-x[qq[j-1]];
        }
        return x;
    }
    void check_regularity(const Network& net,const Vector& x,double time) {
        if(!nullspace.cols()) return;
        Vector g;std::vector<Triplet> entries;boundary(net,x,time,g,&entries);
        for(int c=0;c<hidden_jacobian.outerSize();++c) for(Sparse::InnerIterator e(hidden_jacobian,c);e;++e)
            entries.emplace_back(boundary_rows+e.row(),e.col(),e.value());
        Sparse full(nullspace.cols(),value.size());full.setFromTriplets(entries.begin(),entries.end());
        Sparse j=full*nullspace;
        for(int c=0;c<j.outerSize();++c) for(Sparse::InnerIterator e(j,c);e;++e) e.valueRef()*=z_scale[c];
        j.makeCompressed();endpoint_factor.factor(j,"stage index-one");
    }
    Vector project(const Network& net,const Vector& target,const Vector& guess,double time,
                   double& residual_norm,double& linear_norm,int& iterations,std::size_t& factorizations) {
        const Vector offset=recovery_offset(target);const int nz=static_cast<int>(nullspace.cols());
        Vector z(nz);for(int i=0;i<nz;++i) z[i]=guess[z_variable[i]];
        auto system=[&](const Vector& zvalue,Vector& residual,Sparse* jac) {
            const Vector x=offset+nullspace*zvalue;Vector g;std::vector<Triplet> entries;
            boundary(net,x,time,g,jac?&entries:nullptr);residual.resize(nz);residual.head(boundary_rows)=g;
            residual.tail(hidden.size())=hidden_jacobian*x;
            if(jac) {
                for(int c=0;c<hidden_jacobian.outerSize();++c) for(Sparse::InnerIterator e(hidden_jacobian,c);e;++e)
                    entries.emplace_back(boundary_rows+e.row(),e.col(),e.value());
                Sparse full(nz,value.size());full.setFromTriplets(entries.begin(),entries.end());*jac=full*nullspace;
                // Solve for dimensionless increments; preserve physical z.
                for(int c=0;c<jac->outerSize();++c) for(Sparse::InnerIterator e(*jac,c);e;++e) e.valueRef()*=z_scale[c];
                jac->makeCompressed();
            }
        };
        auto merit=[&](const Vector& zvalue,const Vector& residual) {
            return std::max(residual.lpNorm<Eigen::Infinity>(),physical_boundary_merit(net,offset+nullspace*zvalue,time));
        };
        for(int iter=0;iter<40;++iter) {
            Vector r;Sparse j;system(z,r,&j);residual_norm=merit(z,r);
            require(std::isfinite(residual_norm),"non-finite endpoint residual");
            // This is also the G_x V0 regularity check, including exact steady
            // states. Residual zero does not justify an arbitrary null value.
            if(nz) {endpoint_factor.factor(j,"endpoint/initial index-one");++factorizations;}
            if(residual_norm<=tolerance) {
                iterations=iter;Vector x=offset+nullspace*z;
                const Vector defect=mass_value(x)-target;
                double maximum=0;for(int i=0;i<differential_rows;++i) maximum=std::max(maximum,std::abs(defect[i])/row_scale[i]);
                require(maximum<=1e-8,"endpoint mass target inconsistent with hidden constraints");
                return x;
            }
            const Vector change=endpoint_factor.lu.solve(-r);require(endpoint_factor.lu.info()==Eigen::Success&&change.allFinite(),"endpoint linear solve failed");
            const double lr=(j*change+r).lpNorm<Eigen::Infinity>();linear_norm=std::max(linear_norm,lr);
            require(lr<=1e-9*(1+r.lpNorm<Eigen::Infinity>()),"endpoint linear residual exceeds tolerance");
            bool accepted=false;
            for(double alpha=1;alpha>=1./4096;alpha*=.5) {
                Vector trial=z+alpha*z_scale.cwiseProduct(change),rr;system(trial,rr,nullptr);const double norm=merit(trial,rr);
                if(std::isfinite(norm)&&(norm<residual_norm*(1-1e-4*alpha)||norm<=tolerance)) {z=std::move(trial);accepted=true;break;}
            }
            require(accepted,"endpoint Newton line search failed; state unchanged");
        }
        throw std::runtime_error("Compact iMOC: endpoint Newton failed; state unchanged");
    }
};

CompactSolver::CompactSolver(Network network,CompactMethod method,CompactStageSolve stage_solve)
    :net_(std::move(network)),method_(method),stage_solve_(stage_solve),p_(std::make_unique<Impl>()) {
    const auto start=Clock::now();validate_network(net_);const auto& o=net_.options;
    require(o.cavitation==Cavitation::None,"only single-phase flow is supported");
    require(net_.leaks.empty()&&net_.turbines.empty(),"interior leaks and turbines are outside this milestone");
    require(o.friction==Friction::Fixed||o.friction==Friction::Legacy,"only frozen Darcy friction is supported");
    for(const auto& n:net_.nodes) require(n.kind==NodeKind::Junction||n.kind==NodeKind::Reservoir,"use separate two-port device edges");
    for(const auto& pipe:net_.pipes) require(pipe.friction_flag>=0||pipe.friction_flag==-1,"only fixed Darcy factor or -1 inference is supported");
    // Shared snapshot preparation only; no PRC pressure assembly or step.
    PrcSolver initialization(net_);states_=initialization.state();net_.pipes=initialization.network().pipes;net_.probe_pipe=initialization.network().probe_pipe;
    std::unordered_map<int,int> nodes;std::vector<double> initial_heads;
    for(std::size_t i=0;i<net_.nodes.size();++i) {
        const auto& n=net_.nodes[i];nodes[n.id]=static_cast<int>(i);Impl::Head h;h.node=static_cast<int>(i);h.elevation=n.elevation;h.prescribed=n.reservoir_head;
        h.variable=n.kind==NodeKind::Reservoir?-1:0;p_->heads.push_back(h);initial_heads.push_back(n.kind==NodeKind::Reservoir?n.reservoir_head:n.initial_head);
    }
    base_dt_=std::numeric_limits<double>::infinity();
    for(std::size_t k=0;k<states_.size();++k) {
        const auto& pipe=net_.pipes[k];const auto& state=states_[k];const int n=static_cast<int>(state.h.size()-1);
        std::vector<int> hh(n+1);hh.front()=nodes.at(pipe.start_node);hh.back()=nodes.at(pipe.end_node);
        initial_heads[hh.front()]=state.h.front();initial_heads[hh.back()]=state.h.back();
        for(int j=1;j<n;++j) {hh[j]=static_cast<int>(p_->heads.size());Impl::Head h;h.variable=0;h.elevation=state.z[j];p_->heads.push_back(h);initial_heads.push_back(state.h[j]);}
        p_->pipe_heads.push_back(std::move(hh));base_dt_=std::min(base_dt_,state.dx/state.speed);
    }
    if(o.dt>0) base_dt_=o.dt;
    std::vector<double> values,scales;
    for(std::size_t h=0;h<p_->heads.size();++h) {
        require(std::isfinite(initial_heads[h]),"missing initial head at device-only node");
        if(p_->heads[h].variable>=0) {p_->heads[h].variable=static_cast<int>(values.size());values.push_back(initial_heads[h]);scales.push_back(std::max(1.,std::abs(initial_heads[h])));}
    }
    p_->node_scale.assign(net_.nodes.size(),1e-4);
    for(std::size_t i=0;i<net_.nodes.size();++i) p_->node_scale[i]+=std::abs(net_.nodes[i].demand);
    std::vector<double> rowscales;std::vector<Triplet> massentries;
    for(std::size_t k=0;k<states_.size();++k) {
        const auto& pipe=net_.pipes[k];const auto& state=states_[k];const int n=static_cast<int>(state.h.size()-1);std::vector<int> qq(n+1),cc(n);
        const double qscale=std::max(1e-4,std::abs(pipe.initial_flow)),hscale=std::max({1.,std::abs(state.h.front()),std::abs(state.h.back())});
        for(int j=0;j<=n;++j) {qq[j]=static_cast<int>(values.size());values.push_back(state.q_right[j]);scales.push_back(qscale);}
        for(int j=0;j<n;++j) {
            Impl::Cell c;c.left=p_->pipe_heads[k][j];c.right=p_->pipe_heads[k][j+1];c.ql=qq[j];c.qr=qq[j+1];
            const double beta=o.gravity*state.area,chi=beta/(state.speed*state.speed);
            c.inv_chi_dx=1/(chi*state.dx);c.beta_dx=beta/state.dx;c.gamma=state.fixed_f/(2*pipe.diameter*state.area);c.volume=chi*state.dx;
            cc[j]=static_cast<int>(p_->cells.size());const int row=2*cc[j];p_->cells.push_back(c);rowscales.push_back(hscale);rowscales.push_back(qscale);
            if(p_->heads[c.left].variable>=0) massentries.emplace_back(row,p_->heads[c.left].variable,.5);
            if(p_->heads[c.right].variable>=0) massentries.emplace_back(row,p_->heads[c.right].variable,.5);
            massentries.emplace_back(row+1,c.ql,.5);massentries.emplace_back(row+1,c.qr,.5);
        }
        p_->pipe_flows.push_back(std::move(qq));p_->pipe_cells.push_back(std::move(cc));
        p_->node_scale[p_->pipe_heads[k].front()]+=std::abs(pipe.initial_flow);p_->node_scale[p_->pipe_heads[k].back()]+=std::abs(pipe.initial_flow);
    }
    auto edge=[&](int up,int down,int index,bool pump,double q) {
        Impl::Edge e;e.up=nodes.at(up);e.down=nodes.at(down);e.index=index;e.pump=pump;e.variable=static_cast<int>(values.size());
        e.qscale=std::max(1e-4,std::abs(q));e.hscale=std::max(1.,std::abs(initial_heads[e.up]-initial_heads[e.down]));
        values.push_back(q);scales.push_back(e.qscale);p_->edges.push_back(e);p_->node_scale[e.up]+=std::abs(q);p_->node_scale[e.down]+=std::abs(q);
    };
    for(std::size_t i=0;i<net_.constant_speed_pumps.size();++i) {
        const auto& p=net_.constant_speed_pumps[i];require(p.head_a2<=0&&(p.head_a1<0||p.head_a2<0),"pump curve needs locally decreasing forward branch");
        edge(p.upstream_node,p.downstream_node,static_cast<int>(i),true,p.initial_flow);
    }
    for(std::size_t i=0;i<net_.resistance_valves.size();++i) {
        const auto& v=net_.resistance_valves[i];require(v.resistance>0,"zero-resistance device needs a separate index reduction");
        edge(v.upstream_node,v.downstream_node,static_cast<int>(i),false,v.initial_flow);
    }
    p_->node_row.assign(net_.nodes.size(),-1);
    for(std::size_t i=0;i<net_.nodes.size();++i) if(net_.nodes[i].kind!=NodeKind::Reservoir) p_->node_row[i]=p_->boundary_rows++;
    p_->boundary_rows+=static_cast<int>(p_->edges.size());p_->differential_rows=static_cast<int>(2*p_->cells.size());
    const int nx=static_cast<int>(values.size());require(p_->differential_rows+p_->boundary_rows==nx,"descriptor equation count mismatch");
    p_->value=Eigen::Map<Vector>(values.data(),nx);p_->variable_scale=Eigen::Map<Vector>(scales.data(),nx);
    p_->row_scale=Eigen::Map<Vector>(rowscales.data(),p_->differential_rows);
    p_->mass.resize(p_->differential_rows,nx);p_->mass.setFromTriplets(massentries.begin(),massentries.end());p_->build_recovery();
    const Vector original=p_->value;double linear=0,residual=0;int iterations=0;std::size_t factorizations=0;const auto projection=Clock::now();
    p_->value=p_->project(net_,p_->mass_value(original),original,0,residual,linear,iterations,factorizations);p_->check_branch(net_,p_->value,0);
    compact_diag_.initial_projection_seconds=seconds(projection);compact_diag_.initial_projection_scaled_residual=residual;
    for(const auto& h:p_->heads) if(h.variable>=0) compact_diag_.initial_projection_max_head_change=std::max(compact_diag_.initial_projection_max_head_change,std::abs(p_->value[h.variable]-original[h.variable]));
    for(const auto& qq:p_->pipe_flows) for(int q:qq) compact_diag_.initial_projection_max_flow_change=std::max(compact_diag_.initial_projection_max_flow_change,std::abs(p_->value[q]-original[q]));
    for(const auto& e:p_->edges) compact_diag_.initial_projection_max_flow_change=std::max(compact_diag_.initial_projection_max_flow_change,std::abs(p_->value[e.variable]-original[e.variable]));
    node_heads_.resize(net_.nodes.size());for(std::size_t i=0;i<node_heads_.size();++i) node_heads_[i]=p_->head(p_->value,static_cast<int>(i));
    for(std::size_t k=0;k<states_.size();++k) for(std::size_t j=0;j<states_[k].h.size();++j) {
        states_[k].h[j]=p_->head(p_->value,p_->pipe_heads[k][j]);states_[k].q_left[j]=states_[k].q_right[j]=p_->value[p_->pipe_flows[k][j]];
        states_[k].previous_velocity[j]=states_[k].q_right[j]/states_[k].area;
    }
    for(const auto& e:p_->edges) {CompactDeviceState s;s.upstream_head=node_heads_[e.up];s.downstream_head=node_heads_[e.down];s.flow=p_->value[e.variable];
        if(e.pump) {const auto& pump=net_.constant_speed_pumps[e.index];s.id=pump.id;s.non_return_closed=pump.non_return&&s.flow<=1e-11+1e-9*e.qscale;pumps_.push_back(s);}
        else {const auto& valve=net_.resistance_valves[e.index];s.id=valve.id;s.conductance=valve.conductance_at(0);valves_.push_back(s);}}
    for(const auto& h:p_->heads) {const double v=h.variable<0?h.prescribed:p_->value[h.variable];diag_.min_head=std::min(diag_.min_head,v);diag_.max_head=std::max(diag_.max_head,v);}
    const int ns=method_==CompactMethod::GaussLegendre4?2:1;
    compact_diag_.stage_unknowns=nx*ns;compact_diag_.endpoint_unknowns=p_->nullspace.cols();
    if(stage_solve_==CompactStageSolve::Condensed) {
        p_->build_condensation(ns);compact_diag_.global_stage_unknowns=p_->global_columns.size();
        for(const auto& block:p_->pipe_blocks) compact_diag_.max_pipe_stage_unknowns=std::max(compact_diag_.max_pipe_stage_unknowns,block->columns.size());
    } else compact_diag_.global_stage_unknowns=compact_diag_.stage_unknowns;
    compact_diag_.setup_seconds=seconds(start);
    net_.warnings.push_back("Compact solver retains original PRC point H,Q and cell average/difference operators. Common source-time quadrature replaces crossed PRC friction storage correction. Consistent initial projection preserves cell averages and reports pointwise changes. Selectable full or exact per-pipe Schur stage solve; reduced algebraic endpoint recovery. Time order requires a smooth regular branch.");
}
CompactSolver::~CompactSolver()=default;

void CompactSolver::step(double dt) {
    require(std::isfinite(dt)&&dt>0&&std::isfinite(diag_.time+dt)&&diag_.time+dt>diag_.time,"invalid time step");
    const double time=diag_.time;const int nx=static_cast<int>(p_->value.size()),nd=p_->differential_rows;
    const int ns=method_==CompactMethod::GaussLegendre4?2:1;
    const double s=std::sqrt(3.)/6;const std::array<double,4> a{.25,.25-s,.25+s,.25};const std::array<double,2> c{.5-s,.5+s};
    Vector oldrhs;p_->rhs(p_->value,oldrhs);const Vector oldmass=p_->mass_value(p_->value);
    Vector stage(nx*ns);for(int i=0;i<ns;++i) stage.segment(i*nx,nx)=p_->value;
    auto stage_system=[&](const Vector& x,Vector& residual,Sparse* jac) {
        residual.resize(ns*nx);std::array<Vector,2> rhs,g;std::array<std::vector<Triplet>,2> df,dg;std::vector<Triplet> entries;
        for(int r=0;r<ns;++r) {p_->rhs(x.segment(r*nx,nx),rhs[r],jac?&df[r]:nullptr);p_->boundary(net_,x.segment(r*nx,nx),time+dt*(ns==1?1:c[r]),g[r],jac?&dg[r]:nullptr);}
        for(int st=0;st<ns;++st) {
            Vector rr=p_->mass_value(x.segment(st*nx,nx))-oldmass;
            if(ns==1) rr-=.5*dt*(oldrhs+rhs[0]);else for(int r=0;r<ns;++r) rr-=dt*a[st*ns+r]*rhs[r];
            residual.segment(st*nx,nd)=rr.cwiseQuotient(p_->row_scale);residual.segment(st*nx+nd,p_->boundary_rows)=g[st];
            if(jac) {
                for(int col=0;col<p_->mass.outerSize();++col) for(Sparse::InnerIterator e(p_->mass,col);e;++e)
                    entries.emplace_back(st*nx+e.row(),st*nx+e.col(),e.value()*p_->variable_scale[e.col()]/p_->row_scale[e.row()]);
                for(int r=0;r<ns;++r) for(const auto& e:df[r])
                    entries.emplace_back(st*nx+e.row(),r*nx+e.col(),-dt*(ns==1?.5:a[st*ns+r])*e.value()*p_->variable_scale[e.col()]/p_->row_scale[e.row()]);
                for(const auto& e:dg[st]) entries.emplace_back(st*nx+nd+e.row(),st*nx+e.col(),e.value()*p_->variable_scale[e.col()]);
            }
        }
        if(jac) {jac->resize(ns*nx,ns*nx);jac->setFromTriplets(entries.begin(),entries.end());jac->makeCompressed();}
    };
    auto stage_merit=[&](const Vector& x,const Vector& residual) {
        double norm=residual.lpNorm<Eigen::Infinity>();
        for(int st=0;st<ns;++st) norm=std::max(norm,p_->physical_boundary_merit(net_,x.segment(st*nx,nx),time+dt*(ns==1?1:c[st])));
        return norm;
    };
    const auto stage_start=Clock::now();double stage_norm=0,linear_norm=0;int iterations=0;bool solved=false;Impl::LinearCounters counters;
    for(int iter=0;iter<40;++iter) {
        Vector r;Sparse jac;stage_system(stage,r,&jac);stage_norm=stage_merit(stage,r);require(std::isfinite(stage_norm),"non-finite stage residual");
        if(stage_norm<=tolerance) {iterations=iter;solved=true;break;}
        Vector change;
        if(stage_solve_==CompactStageSolve::Condensed) change=p_->condensed_solve(jac,r,counters);
        else {
            const auto linear_start=Clock::now();p_->stage_factor.factor(jac,"stage");++counters.global_factors;
            change=p_->stage_factor.lu.solve(-r);
            require(p_->stage_factor.lu.info()==Eigen::Success&&change.allFinite(),"stage linear solve failed");
            counters.global+=seconds(linear_start);
        }
        const double lr=(jac*change+r).lpNorm<Eigen::Infinity>();linear_norm=std::max(linear_norm,lr);require(lr<=1e-9*(1+r.lpNorm<Eigen::Infinity>()),"stage linear residual exceeds tolerance");
        bool accepted=false;
        for(double alpha=1;alpha>=1./4096;alpha*=.5) {
            Vector trial=stage;for(int st=0;st<ns;++st) trial.segment(st*nx,nx)+=alpha*p_->variable_scale.cwiseProduct(change.segment(st*nx,nx));
            Vector rr;stage_system(trial,rr,nullptr);const double norm=stage_merit(trial,rr);
            if(std::isfinite(norm)&&(norm<stage_norm*(1-1e-4*alpha)||norm<=tolerance)) {stage=std::move(trial);accepted=true;break;}
        }
        require(accepted,"stage Newton line search failed; state and time unchanged");
    }
    require(solved,"stage Newton failed; state and time unchanged");
    std::array<Vector,2> rhs;double external=0,hidden_norm=0;Vector target=oldmass;
    auto inflow=[&](const Vector& x) {double f=0;for(const auto& qq:p_->pipe_flows) f+=x[qq.front()]-x[qq.back()];return f;};
    if(ns==1) {target+=.5*dt*oldrhs;external=.5*dt*inflow(p_->value);}
    for(int st=0;st<ns;++st) {
        const Vector x=stage.segment(st*nx,nx);p_->check_branch(net_,x,time+dt*(ns==1?1:c[st]));
        p_->check_regularity(net_,x,time+dt*(ns==1?1:c[st]));p_->rhs(x,rhs[st]);target+=.5*dt*rhs[st];external+=.5*dt*inflow(x);
        if(p_->hidden_jacobian.rows()) hidden_norm=std::max(hidden_norm,(p_->hidden_jacobian*x).lpNorm<Eigen::Infinity>());
    }
    const double stage_seconds=seconds(stage_start);
    const auto endpoint_start=Clock::now();double endpoint_norm=0;int endpoint_iterations=0;std::size_t endpoint_factors=0;
    // The stage extrapolation supplies only a guess. Projection enforces the
    // weighted differential update, explicit g and exact hidden constraints.
    Vector guess=ns==1?Vector(stage.head(nx)):Vector(p_->value+std::sqrt(3.)*(stage.tail(nx)-stage.head(nx)));
    Vector next=p_->project(net_,target,guess,time+dt,endpoint_norm,linear_norm,endpoint_iterations,endpoint_factors);
    p_->check_branch(net_,next,time+dt);if(p_->hidden_jacobian.rows()) hidden_norm=std::max(hidden_norm,(p_->hidden_jacobian*next).lpNorm<Eigen::Infinity>());
    const double endpoint_seconds=seconds(endpoint_start);
    auto newstates=states_;auto newnodes=node_heads_;auto newpumps=pumps_,newvalves=valves_;double minhead=1e300,maxhead=-1e300,maxcfl=0,storage=0;
    for(std::size_t h=0;h<p_->heads.size();++h) {const double v=p_->head(next,static_cast<int>(h));minhead=std::min(minhead,v);maxhead=std::max(maxhead,v);if(h<newnodes.size()) newnodes[h]=v;}
    for(std::size_t k=0;k<newstates.size();++k) {
        auto& state=newstates[k];for(std::size_t j=0;j<state.h.size();++j) {
            state.h[j]=p_->head(next,p_->pipe_heads[k][j]);state.q_left[j]=state.q_right[j]=next[p_->pipe_flows[k][j]];state.previous_velocity[j]=state.q_right[j]/state.area;
        }
        maxcfl=std::max(maxcfl,state.speed*dt/state.dx);
    }
    for(std::size_t i=0;i<p_->cells.size();++i) {const auto& cell=p_->cells[i];storage+=cell.volume*.5*((p_->head(next,cell.left)-p_->head(p_->value,cell.left))+(p_->head(next,cell.right)-p_->head(p_->value,cell.right)));}
    for(const auto& e:p_->edges) {auto& output=e.pump?newpumps[e.index]:newvalves[e.index];output.upstream_head=newnodes[e.up];output.downstream_head=newnodes[e.down];output.flow=next[e.variable];
        if(e.pump) output.non_return_closed=net_.constant_speed_pumps[e.index].non_return&&output.flow<=1e-11+1e-9*e.qscale;
        else output.conductance=net_.resistance_valves[e.index].conductance_at(time+dt);}
    Vector g;p_->boundary(net_,next,time+dt,g);double junction=0;
    for(std::size_t n=0;n<net_.nodes.size();++n) if(p_->node_row[n]>=0) junction=std::max(junction,std::abs(g[p_->node_row[n]]*p_->node_scale[n]));
    require(junction<=1e-10,"junction flow residual exceeds tolerance");const double balance=storage-external;
    require(std::abs(balance)<=1e-8*(1+std::abs(storage)+std::abs(external)),"physical storage balance failed");
    p_->value=std::move(next);states_=std::move(newstates);node_heads_=std::move(newnodes);pumps_=std::move(newpumps);valves_=std::move(newvalves);
    diag_.time=time+dt;diag_.dt=dt;diag_.max_cfl=maxcfl;diag_.min_head=minhead;diag_.max_head=maxhead;diag_.max_junction_residual=junction;++diag_.steps;
    compact_diag_.max_stage_scaled_residual=stage_norm;compact_diag_.max_endpoint_scaled_residual=endpoint_norm;compact_diag_.max_hidden_scaled_residual=hidden_norm;compact_diag_.max_linear_scaled_residual=linear_norm;
    compact_diag_.physical_storage_change=storage;compact_diag_.integrated_external_inflow=external;compact_diag_.physical_storage_residual=balance;compact_diag_.cumulative_storage_residual+=balance;
    compact_diag_.last_newton_iterations=iterations;compact_diag_.endpoint_newton_iterations=endpoint_iterations;compact_diag_.stage_seconds=stage_seconds;compact_diag_.endpoint_seconds=endpoint_seconds;
    compact_diag_.stage_factorizations=counters.local_factors+counters.global_factors;compact_diag_.endpoint_factorizations=endpoint_factors;
    compact_diag_.local_factorizations=counters.local_factors;compact_diag_.global_factorizations=counters.global_factors;
    compact_diag_.stage_partition_seconds=counters.partition;compact_diag_.local_elimination_seconds=counters.local;
    compact_diag_.global_linear_seconds=counters.global;compact_diag_.local_recovery_seconds=counters.recovery;
    compact_diag_.stage_regularity_factorizations=static_cast<std::size_t>(ns);
}
void CompactSolver::run(const Observer& observer) {
    if(observer) observer(diag_.time,states_,diag_);
    while(diag_.time<net_.options.duration) {
        const double remaining=net_.options.duration-diag_.time;if(remaining<=1e-13*std::max(1.,net_.options.duration)) break;
        step(std::min(base_dt_,remaining));
        if(observer&&(diag_.steps%static_cast<std::size_t>(net_.options.output_every)==0||diag_.time>=net_.options.duration)) observer(diag_.time,states_,diag_);
    }
}
}
