#include "v50/gas_properties.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <vector>
int main(int argc,char**argv){
 std::ifstream f(argv[1]);std::string line;std::getline(f,line);std::vector<double> p,r;
 while(std::getline(f,line)){std::replace(line.begin(),line.end(),',',' ');std::istringstream s(line);double a,b;s>>a>>b;p.push_back(a);r.push_back(b);}
 auto eos=v50::gas::IsothermalEOS::tabulated({"audit","audit",argv[1],283.15,.0174,"fixed"},p,r);
 std::cout<<std::setprecision(17);
 for(int j=0;j<=10000;++j){double a=3e6+j*(5e6/10000);auto e=eos.evaluate(a);std::cout<<a<<','<<e.density<<','<<e.drho_dp<<'\n';}
}
