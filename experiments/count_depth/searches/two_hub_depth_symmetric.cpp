// Exact fixed-count K(2,r) search modulo simultaneous wire/input relabeling.
// Pruning, for C = 3r+2 and r >= 3 (Lemma 1 and Section 4 of the paper): s = 1 and J >= r-2 >= 1, so some
// gate is controlled by an even label that is not a requirement.  This label is the only unmarked even
// output, so no requirement is created twice, 0 is never an output, and odd outputs come only from even
// targets.  Clean ancillas are then idle, so the search without ancillas is enough.
// Usage: two_hub_depth_symmetric r maxD state_limit   (3 <= r <= 5)
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using U=uint64_t;using Path=__uint128_t;
struct Gate{int c,t;};struct Layer{U bits=0;std::vector<int>ids;};
struct Node{Path path=0;uint8_t cost=0;};using Map=std::unordered_map<U,Node>;
struct P{std::vector<int> p,imap;std::vector<U> lm,mm;std::vector<int> layer;};
struct Canon{U label;uint16_t perm;};
int r,N,cap,lb,mb,shift;U LM,MM,FULL,init;std::vector<Gate>gates;std::vector<Layer>layers;std::vector<int>cls;
std::vector<P> perms;std::vector<std::vector<int>>comp;std::unordered_map<U,Canon>canon;std::unordered_map<U,std::vector<int>>stab;
size_t limit=1000000;size_t cachelimit=5000000;
void gen(int used,Layer &l){int c=0;while(c<N&&(used&(1<<c)))++c;if(c==N){layers.push_back(l);return;}gen(used|(1<<c),l);for(int i=0;i<(int)gates.size();++i){auto[a,b]=gates[i];if(a!=c&&b!=c)continue;int o=a==c?b:a;if(used&(1<<o))continue;l.bits|=1ull<<i;l.ids.push_back(i);gen(used|(1<<c)|(1<<o),l);l.ids.pop_back();l.bits^=1ull<<i;}}
int get(U x,int i){return(x>>(N*i))&((1<<N)-1);}U key(U lab,U m,int e){return lab|(m<<lb)|(U(e)<<(lb+mb));}
U transform(U lab,int p){U y=0;auto&t=perms[p].lm;for(int i=0;i<N;++i)y|=t[i*(1<<N)+get(lab,i)];return y;}
int idx(const std::vector<int>&p){for(int i=0;i<(int)perms.size();++i)if(perms[i].p==p)return i;throw std::logic_error("permutation");}
std::vector<int> inverse;void setup(){
 std::vector<int> b(r);std::iota(b.begin(),b.end(),2);do{for(int a=0;a<2;++a){P p;p.p={a,1-a};p.p.insert(p.p.end(),b.begin(),b.end());perms.push_back(p);}}while(std::next_permutation(b.begin(),b.end()));
 std::unordered_map<U,int> li;for(int i=0;i<(int)layers.size();++i)li[layers[i].bits]=i;
 int gc[7][7];for(int i=0;i<(int)gates.size();++i)gc[gates[i].c][gates[i].t]=i;
 for(auto &p:perms){p.imap.resize(N);for(int i=0;i<N;++i)p.imap[p.p[i]]=i;inverse.push_back(idx(p.imap));p.lm.resize(N*(1<<N));
  for(int i=0;i<N;++i)for(int x=0;x<(1<<N);++x){U y=0;for(int j=0;j<N;++j)if(x&(1<<j))y|=1ull<<p.p[j];p.lm[i*(1<<N)+x]=y<<(N*p.p[i]);}
  p.mm.resize(1<<mb);for(int m=0;m<(1<<mb);++m){U y=0;for(int a=0;a<2;++a)for(int j=0;j<r;++j)if(m&(1<<(a*r+j)))y|=1ull<<(p.p[a]*r+p.p[j+2]-2);p.mm[m]=y;}
  p.layer.resize(layers.size());for(int k=0;k<(int)layers.size();++k){U bits=0;for(int i:layers[k].ids)bits|=1ull<<gc[p.p[gates[i].c]][p.p[gates[i].t]];p.layer[k]=li.at(bits);}
 }
 comp.resize(perms.size(),std::vector<int>(perms.size()));for(int i=0;i<(int)perms.size();++i)for(int j=0;j<(int)perms.size();++j){std::vector<int>p(N);for(int k=0;k<N;++k)p[k]=perms[i].p[perms[j].p[k]];comp[i][j]=idx(p);}
}
Canon labelcanon(U lab){auto it=canon.find(lab);if(it!=canon.end())return it->second;
 U best=~0ull;int b=-1;std::vector<U>v;v.reserve(perms.size());for(int i=0;i<(int)perms.size();++i){U x=transform(lab,i);v.push_back(x);if(x<best){best=x;b=i;}}
 if(!stab.count(best)){std::vector<int>s;for(int i=0;i<(int)v.size();++i)if(v[i]==best)s.push_back(comp[i][inverse[b]]);stab[best]=std::move(s);}
 if(canon.size()+v.size()<cachelimit){for(int i=0;i<(int)v.size();++i)canon.emplace(v[i],Canon{best,(uint16_t)comp[b][inverse[i]]});}
 return {best,(uint16_t)b};}
std::pair<U,int> maskcanon(U lab,U mask){U best=mask;int p=0;for(int i:stab.at(lab)){U x=perms[i].mm[mask];if(x<best){best=x;p=i;}}return {best,p};}
Path transformpath(Path p,int d,int perm){Path x=0;for(int i=0;i<d;++i){int j=(p>>(shift*i))&((1ull<<shift)-1);x|=Path(perms[perm].layer[j])<<(shift*i);}return x;}
Map extend(const Map&old,int step){Map next;next.reserve(std::min(limit,old.size()*5+1));U last=~0ull,valid=0;std::array<U,42>dx{},seen{};std::array<int,42>ex{};std::vector<std::pair<U,Node>>ordered(old.begin(),old.end());std::sort(ordered.begin(),ordered.end(),[](auto&a,auto&b){return(a.first&LM)<(b.first&LM);});
 for(const auto&[k,node]:ordered){U lab=k&LM,mask=(k>>lb)&MM;int e=k>>(lb+mb);if(lab!=last){last=lab;valid=0;for(int i=0;i<(int)gates.size();++i){auto[c,t]=gates[i];int a=get(lab,c),b=get(lab,t),z=a^b;dx[i]=U(a)<<(N*t);seen[i]=0;ex[i]=0;int s=cls[z];if(s>=0)seen[i]=1ull<<s;else if(s==-1){if(__builtin_parity((unsigned)b)||!__builtin_parity((unsigned)a))continue;}else{if(!z||(r>=5&&z!=3))continue;ex[i]=1;}valid|=1ull<<i;}}
  for(int j=0;j<(int)layers.size();++j){auto&l=layers[j];if(l.bits&~valid)continue;int c=node.cost+l.ids.size();if(c>cap)continue;int ee=e;U p=0,d=0;for(int i:l.ids){ee+=ex[i];p|=seen[i];d^=dx[i];}if(ee>1||(p&mask))continue;U m=mask|p;if(c-__builtin_popcountll(m)-ee>r+1)continue;
   auto x=labelcanon(lab^d);auto[m2,p2]=maskcanon(x.label,perms[x.perm].mm[m]);U k2=key(x.label,m2,ee);auto it=next.find(k2);if(it==next.end()||c<it->second.cost){int pp=comp[p2][x.perm];next[k2]={transformpath(node.path|(Path(j)<<(shift*step)),step+1,pp),(uint8_t)c};}}
  if(next.size()>limit)throw std::runtime_error("state limit");
 }return next;}
std::vector<int>decode(Path p,int d){std::vector<int>x;for(int i=0;i<d;++i)x.push_back((p>>(shift*i))&((1ull<<shift)-1));return x;}
bool join(const Map&f,const Map&b,int fd,int bd,int D){for(auto&[k,v]:f){U lab=k&LM,m=(k>>lb)&MM,missing=FULL^m;for(U sub=m;;sub=(sub-1)&m){U want=missing|sub;auto[canonmask,p]=maskcanon(lab,want);for(int e=0;e<=1;++e){auto it=b.find(key(lab,canonmask,e));if(it!=b.end()&&v.cost+it->second.cost<=cap){auto x=decode(v.path,fd),y=decode(transformpath(it->second.path,bd,inverse[p]),bd);x.insert(x.end(),y.rbegin(),y.rend());std::cout<<"{\"r\":"<<r<<",\"count_cap\":"<<cap<<",\"depth_cap\":"<<D<<",\"status\":\"sat\",\"count\":"<<int(v.cost+it->second.cost)<<",\"layers\":[";for(size_t j=0;j<x.size();++j){if(j)std::cout<<",";std::cout<<"[";bool first=true;for(int i:layers[x[j]].ids){if(!first)std::cout<<",";first=false;std::cout<<"["<<gates[i].c<<","<<gates[i].t<<"]";}std::cout<<"]";}std::cout<<"]}"<<std::endl;return true;}}if(!sub)break;}}
 std::cout<<"{\"r\":"<<r<<",\"count_cap\":"<<cap<<",\"depth_cap\":"<<D<<",\"status\":\"unsat\",\"forward_entries\":"<<f.size()<<",\"backward_entries\":"<<b.size()<<"}"<<std::endl;return false;}
int main(int argc,char**argv){if(argc!=4)return 2;r=atoi(argv[1]);int maxD=atoi(argv[2]);limit=std::stoull(argv[3]);N=r+2;cap=3*r+2;lb=N*N;mb=2*r;if(r<3||r>5||lb+mb+1>64)return 2;LM=(1ull<<lb)-1;MM=FULL=(1ull<<mb)-1;cls.resize(1<<N);for(int x=0;x<(1<<N);++x)cls[x]=__builtin_parity((unsigned)x)?-1:-2;for(int a=0;a<2;++a)for(int j=0;j<r;++j)cls[(1<<a)|(1<<(j+2))]=a*r+j;for(int i=0;i<N;++i){init|=(1ull<<i)<<(N*i);for(int j=0;j<N;++j)if(i!=j)gates.push_back({i,j});}Layer l;gen(0,l);shift=0;while((1ull<<shift)<layers.size())++shift;if(shift*((maxD+1)/2)>128)return 2;setup();labelcanon(init);std::cerr<<"r="<<r<<" matchings="<<layers.size()<<" symmetries="<<perms.size()<<std::endl;Map prev{{key(init,0,0),{0,0}}};try{for(int k=1;k<=(maxD+1)/2;++k){Map curr=extend(prev,k-1);std::cerr<<"half="<<k<<" entries="<<curr.size()<<" label_cache="<<canon.size()<<std::endl;if(2*k-1<=maxD&&join(prev,curr,k-1,k,2*k-1))return 0;if(2*k<=maxD&&join(curr,curr,k,k,2*k))return 0;prev.swap(curr);}}catch(const std::exception&e){std::cout<<"{\"status\":\"inconclusive\",\"reason\":\""<<e.what()<<"\"}"<<std::endl;return 3;}}
