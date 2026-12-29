// Exact minimum CX depth for K(m,m) parity coverage, all-to-all, no ancilla, registers restored.
// Meet in the middle: a circuit of depth d1+d2 = forward path to matrix M, then the reverse of another forward path to M.
// Usage: ./exhaust m maxhalf [tree] [stream] [ancillas]   (stream=1: test depth 2*maxhalf+1 without storing; ancillas: clean, restored to 0)
// tree=1: every label must have weight <= 2 at all times.  Build: g++ -O2 -fopenmp -std=c++17 -o exhaust exhaust.cpp
#include <bits/stdc++.h>
using namespace std; typedef unsigned __int128 U; struct HU{size_t operator()(U x)const{return std::hash<unsigned long long>()((unsigned long long)x*0x9E3779B97F4A7C15ULL^(unsigned long long)(x>>64));}};
int m,n,v,TREE,ANC; vector<vector<pair<int,int>>> layers;
void gen(int i,vector<char>&used,vector<pair<int,int>>&cur){ while(i<n&&used[i])i++; if(i>=n){if(cur.size())layers.push_back(cur);return;}
 used[i]=1; gen(i+1,used,cur); for(int j=i+1;j<n;j++)if(!used[j]){used[j]=1;cur.push_back({i,j});gen(i+1,used,cur);cur.back()={j,i};gen(i+1,used,cur);cur.pop_back();used[j]=0;} used[i]=0; }
inline int row(U M,int w){return (int)((M>>(w*v))&((1<<v)-1));}
inline unsigned cov(U M){unsigned c=0;for(int w=0;w<n;w++){int r=row(M,w);if(__builtin_popcount(r)==2){int a=r&((1<<m)-1),b=r>>m;if(a&&b)c|=1u<<(__builtin_ctz(a)*m+__builtin_ctz(b));}}return c;}
inline bool okT(U M){for(int w=0;w<n;w++)if(__builtin_popcount(row(M,w))>2)return false;return true;}
typedef unordered_map<U,vector<unsigned>,HU> Map;
bool add(vector<unsigned>&v,unsigned c){for(unsigned x:v)if((x&c)==c)return false; size_t k=0;for(unsigned x:v)if((x&c)!=x)v[k++]=x;v.resize(k);v.push_back(c);return true;}
int main(int c,char**av){ m=atoi(av[1]);v=2*m;int H=atoi(av[2]);TREE=c>3&&atoi(av[3]);ANC=c>5?atoi(av[5]):0;n=v+ANC; vector<char>u(n);vector<pair<int,int>>cur;gen(0,u,cur);
 U I=0;for(int w=0;w<v;w++)I|=(U)1<<(w*v+w); unsigned FULL=(1u<<(m*m))-1; vector<Map>L(H+1); L[0][I]={0};
 printf("m=%d layers=%zu tree=%d ancillas=%d\n",m,layers.size(),TREE,ANC);
 for(int d=1;d<=H;d++){ for(auto&kv:L[d-1])for(auto&ly:layers){U M=kv.first;for(auto&g:ly)M^=(U)row(M,g.first)<<(g.second*v); if(TREE&&!okT(M))continue; unsigned cc=cov(M);auto&dst=L[d][M];for(unsigned x:kv.second)add(dst,x|cc);}
  size_t s=0;for(auto&kv:L[d])s+=kv.second.size(); printf("depth %d: %zu matrices, %zu (matrix,mask) pairs\n",d,L[d].size(),s);fflush(stdout);
  for(int e=max(0,d-1);e<=d;e++){ long hit=0; for(auto&kv:L[d]){auto it=L[e].find(kv.first);if(it==L[e].end())continue;bool f=false;for(unsigned x:kv.second){for(unsigned y:it->second)if((x|y)==FULL){f=true;break;}if(f)break;}hit+=f;}
   printf("  total depth %d: %s (%ld meeting matrices)\n",d+e,hit?"POSSIBLE":"impossible",hit);fflush(stdout); if(hit)return 0;} }
 if(c>4&&atoi(av[4])){ // streamed extra layer: depth H+1 meets depth H, nothing stored
  vector<pair<U,vector<unsigned>>> V(L[H].begin(),L[H].end()); const Map&R=L[H]; long hit=0;
  #pragma omp parallel for schedule(dynamic,4096) reduction(+:hit)
  for(size_t i=0;i<V.size();i++){ for(auto&ly:layers){U M=V[i].first;for(auto&g:ly)M^=(U)row(M,g.first)<<(g.second*v); if(TREE&&!okT(M))continue; auto it=R.find(M); if(it==R.end())continue; unsigned cc=cov(M); bool f=false;
    for(unsigned x:V[i].second){for(unsigned y:it->second)if(((x|cc)|y)==FULL){f=true;break;}if(f)break;} hit+=f; } }
  printf("  total depth %d: %s (%ld hits)\n",2*H+1,hit?"POSSIBLE":"impossible",hit); } }
