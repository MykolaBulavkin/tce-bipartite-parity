// Exact search for K(2,r) with at most 3r+2 CX: is there a restored circuit of depth at most D?
// Pruning, for C = 3r+2 and r >= 3 (Lemma 1 and Section 4 of the paper): s = 1 and J >= r-2 >= 1, so some
// gate is controlled by an even label that is not a requirement.  This label is the only unmarked even
// output, so no requirement is created twice, 0 is never an output, and odd outputs come only from even
// targets.  Clean ancillas are then idle, so the search without ancillas is enough.
// Written independently of two_hub_depth_symmetric.cpp; no use of symmetry.  Usage: two_hub_depth r D
// Supported: r = 3 and 4.  States are packed into 64 bits, which overflows from r = 6 on; time and memory
// grow exponentially, and r = 5 was not run with this program.
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int r,n,CAP; vector<vector<pair<int,int>>> L; map<int,int> Pidx;
void gen(vector<int> ws, vector<pair<int,int>> cur){ if(ws.empty()){ if(!cur.empty()) L.push_back(cur); return;}
  int w=ws[0]; vector<int> rest(ws.begin()+1,ws.end()); gen(rest,cur);
  for(size_t i=0;i<rest.size();i++){ vector<int> rr=rest; int v=rr[i]; rr.erase(rr.begin()+i);
    auto c1=cur; c1.push_back({w,v}); gen(rr,c1); auto c2=cur; c2.push_back({v,w}); gen(rr,c2);} }
u64 pack(const vector<int>&x,int mask,int e){u64 k=0;for(int i=0;i<n;i++)k=(k<<n)|x[i];k=(k<<(2*r))|mask;return (k<<1)|e;}
struct St{vector<int> lab;int mask,e,c;};
unordered_map<u64,int> expandAll(int k, vector<St>&all){
  unordered_map<u64,int> best; vector<St> cur; St s0; s0.lab.resize(n); for(int i=0;i<n;i++)s0.lab[i]=1<<i; s0.mask=0;s0.e=0;s0.c=0;
  cur.push_back(s0); best[pack(s0.lab,0,0)]=0; all.push_back(s0);
  for(int step=0;step<k;step++){ unordered_map<u64,int> nb; vector<St> nxt;
    for(auto&s:cur) for(auto&lay:L){ St t=s; bool ok=true;
      for(auto [c,g]:lay){ int old=t.lab[g], ctl=t.lab[c]; int out=old^ctl; t.c++;
        if(t.c>CAP){ok=false;break;}
        int par=__builtin_popcount(out)&1, opar=__builtin_popcount(old)&1;
        if(out==0){ok=false;break;}
        if(par){ if(opar){ok=false;break;} }            // odd output must be a death
        else { auto it=Pidx.find(out); if(it!=Pidx.end()){ if(t.mask>>it->second&1){ok=false;break;} t.mask|=1<<it->second; }
               else { if(t.e){ok=false;break;} t.e=1; } }
        t.lab[g]=out; }
      if(!ok) continue; u64 key=pack(t.lab,t.mask,t.e); auto it=nb.find(key);
      if(it==nb.end()||it->second>t.c){ nb[key]=t.c; nxt.push_back(t);} }
    // keep only best-cost copies
    vector<St> dedup; for(auto&t:nxt){ if(nb[pack(t.lab,t.mask,t.e)]==t.c){ dedup.push_back(t); nb[pack(t.lab,t.mask,t.e)]=-1-t.c; } }
    for(auto&t:dedup){ u64 key=pack(t.lab,t.mask,t.e); auto it=best.find(key); if(it==best.end()||it->second>t.c){best[key]=t.c; all.push_back(t);} }
    cur.swap(dedup); fprintf(stderr,"layer %d states %zu\n",step+1,cur.size()); }
  return best; }
int main(int argc,char**argv){
  if(argc!=3){ fprintf(stderr,"usage: two_hub_depth r D   (r = 3 or 4, 1 <= D <= 20)\n"); return 2; }
  r=atoi(argv[1]); int D=atoi(argv[2]);
  if(r<3||r>4||D<1||D>20){ fprintf(stderr,"unsupported range: need r = 3 or 4 and 1 <= D <= 20\n"); return 2; }
  n=2+r; CAP=3*r+2;
  for(int a=0;a<2;a++)for(int j=0;j<r;j++)Pidx[(1<<a)|(1<<(2+j))]=a*r+j;
  vector<int> ws(n); iota(ws.begin(),ws.end(),0); gen(ws,{});
  int k1=(D+1)/2,k2=D/2; vector<St> A,B; expandAll(k1,A); if(k2==k1) B=A; else expandAll(k2,B);
  // join on labels: index B by labels
  unordered_map<u64,vector<pair<int,int>>> idx; int FULL=(1<<(2*r))-1;
  for(auto&s:B){u64 k=0;for(int i=0;i<n;i++)k=(k<<n)|s.lab[i]; idx[k].push_back({s.mask,s.c});}
  bool ok=false; for(auto&s:A){u64 k=0;for(int i=0;i<n;i++)k=(k<<n)|s.lab[i]; auto it=idx.find(k); if(it==idx.end())continue;
    for(auto [m,c]:it->second) if(((m|s.mask)==FULL)&&c+s.c<=CAP){ok=true;break;} if(ok)break;}
  printf("K(2,%d) C<=%d D<=%d feasible=%d (half states %zu/%zu)\n",r,CAP,D,ok,A.size(),B.size()); }
