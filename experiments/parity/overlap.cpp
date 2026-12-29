// Overlapped moving break: outside differences are read into idle gap wires while the traversal goes on.
// Build: g++ -O2 -std=c++17 -fpermissive -w -DLIM=50 -o overlap overlap.cpp   (LIM = time limit in seconds)
// Run:   ./overlap m l_from l_to l_step gates.txt ; then python3 check_gates.py gates.txt
#include <bits/stdc++.h>
using namespace std; typedef pair<int,int> G; typedef vector<int> V; typedef bitset<2048> B;
void prefix(const V&q, vector<G>&o){ if(q.size()<2)return; for(size_t i=0;i+1<q.size();i+=2)o.push_back({q[i],q[i+1]});
 V r; for(size_t i=1;i<q.size();i+=2)r.push_back(q[i]); prefix(r,o); for(size_t i=1;i+1<q.size();i+=2)o.push_back({q[i],q[i+1]}); }
int asap(const vector<G>&g,int n){V d(n);for(auto&x:g)d[x.first]=d[x.second]=max(d[x.first],d[x.second])+1;return *max_element(d.begin(),d.end());}
bool verify(const vector<G>&g,int m){ vector<B>L(2*m); for(int i=0;i<2*m;i++)L[i][i]=1; vector<char>s(m*m);
 for(auto&x:g){L[x.second]^=L[x.first]; if(x.second>=m&&L[x.second].count()==2){int a=L[x.second]._Find_first(),b=L[x.second]._Find_next(a); if(a<m&&b>=m)s[a*m+b-m]=1;}}
 for(int i=0;i<2*m;i++){B z;z[i]=1;if(L[i]!=z)return false;} return accumulate(s.begin(),s.end(),0)==m*m; }
// l: break step, c: extra reads allowed per gap wire, e0: first break. Returns empty on stall.
double al=1; int mode=0;
vector<G> build(int m,int l,int c,int e0,int&K){ vector<G>g; K=0; e0%=m; int e=e0; V q; for(int i=0;i<m;i++)q.push_back((e+i)%m);
 for(int j=0;j<m;j++)g.push_back({j,m+j}); vector<G>p; prefix(q,p); g.insert(g.end(),p.rbegin(),p.rend());
 vector<B>A(m),D(m); for(int i=0;i<m;i++){D[i][i]=1;D[i][(i+m-1)%m]=1;A[i]=D[i];} A[e]=0;A[e][e]=1;
 vector<char>ex(m,1),busy(m); ex[e]=0; V rem(m,m-1),pos(m); vector<V>at(m); // at[v]: tokens whose last crossed vertex is v
 for(int j=0;j<m;j++){pos[j]=j;if(m>1)at[j].push_back(j);} int left=m;
 auto cx=[&](int a,int b){g.push_back({a,b});A[b]^=A[a];busy[a]=busy[b]=1;ex[b]=(A[b]==D[b]);};
 // relocation state
 int st=0,f=0; V in; vector<V>part(m); vector<char>O(m); int nO=0; vector<vector<G>>tr; size_t ti=0; vector<pair<int,int>>un; 
 auto need=[&](int x){int b=-1;for(int j:at[(x+m-1)%m])b=max(b,rem[j]);return b;};
 for(int t=0;t<6*m+400;t++){ if(!left)break; fill(busy.begin(),busy.end(),0);
  // pending restores of the previous relocation, nearest to the old break first
  for(size_t k=0;k<un.size();){auto[x,w]=un[k]; if(!busy[x]&&!busy[w]&&ex[x]){cx(x,w);un.erase(un.begin()+k);}else k++;}
  if(st==0){ bool any=false; for(int j=0;j<m&&!any;j++)if(rem[j]){int d=((e-pos[j])%m+m)%m; if(d==0)d=m; if(d<=rem[j])any=true;}
   if(any){ f=(e+l)%m; in.clear(); for(int i=1;i<l;i++)in.push_back((e+i)%m); fill(O.begin(),O.end(),1);O[e]=O[f]=0;for(int x:in)O[x]=0; nO=m-1-l; for(auto&v:part)v.clear(); st=1; } }
  if(st==1){ bool clear=true; vector<int> safe; // gap wires all earlier tokens have already crossed
   for(int i=1;i<=l;i++){int w=(e+i)%m; for(int j:at[(w+m-1)%m])if(rem[j])clear=false; if(!clear)break; if(i<l&&ex[w])safe.push_back(i); if(i<l&&!ex[w]&&part[w].size())safe.push_back(i);}
   vector<pair<int,int>>cand; if(nO){for(int x=0;x<m;x++)if(O[x]&&ex[x]&&!busy[x])cand.push_back({need(x),x}); sort(cand.begin(),cand.end());}
   if(mode&1){int mx=0;for(int j=0;j<m;j++)mx=max(mx,rem[j]);vector<pair<int,int>>k2;for(auto&u:cand)if(u.first<mx||u.first<0)k2.push_back(u);cand=k2;} if(mode&2)reverse(safe.begin(),safe.end());
   size_t ci=0; for(int k=safe.size();k--;){int i=safe[k],w=(e+i)%m; if(ci>=cand.size())break; if(busy[w]||(double)part[w].size()>=max(1.0,al*i+c))continue; bool pend=false; for(auto&u:un)if(u.second==w||u.first==w)pend=true; if(pend)continue;
     int x=cand[ci++].second; cx(x,w);part[w].push_back(x);O[x]=0;nO--; }
   bool done=clear&&nO==0&&ex[f]; for(int w:in){if(!part[w].size()&&!ex[w])done=false; }
   for(auto&u:un)if(u.first==f||u.second==f||((u.first-e+m)%m<l&&(u.first-e+m)%m>0)||((u.second-e+m)%m<l&&(u.second-e+m)%m>0))done=false;
   if(done){ // tree over gap wires, with the exchange e<->f in front of the last gate
     tr.clear(); V w=in; while(w.size()>1){vector<G>L;V n;for(size_t i=0;i+1<w.size();i+=2){L.push_back({w[i+1],w[i]});n.push_back(w[i]);}if(w.size()%2)n.push_back(w.back());tr.push_back(L);w=n;}
     int d=tr.size(); while((int)tr.size()<2)tr.insert(tr.begin(),vector<G>()),d++; tr[d-2].push_back({e,f});tr[d-1].push_back({f,e});
     vector<vector<G>>up(tr.begin(),tr.end()); if(w.size())tr.push_back({{w[0],e}}); for(int i=d;i--;){vector<G>L;for(auto&x:up[i])if(x.first!=e&&x.second!=e)L.push_back(x);if(L.size())tr.push_back(L);} ti=0; st=2; } }
  if(st==2){ bool ok=true; for(auto&x:tr[ti])if(busy[x.first]||busy[x.second])ok=false; // layer-synchronous
    if(ok){for(auto&x:tr[ti])cx(x.first,x.second); if(++ti==tr.size()){ for(int i=1;;i++){bool a=false;for(int w:in)if((int)part[w].size()>=i){un.push_back({part[w][i-1],w});a=true;}if(!a)break;} e=f; st=0; K++; } } }
  // traversal
  vector<pair<int,int>>mv; for(int x=0;x<m;x++)if(ex[x]&&!busy[x]){int b=-1,bj=-1;for(int j:at[(x+m-1)%m])if(rem[j]>b){b=rem[j];bj=j;} if(b>0)mv.push_back({x,bj});}
  for(auto&[x,j]:mv){g.push_back({x,m+j});busy[x]=1;auto&v=at[(x+m-1)%m];v.erase(find(v.begin(),v.end(),j));pos[j]=x;if(--rem[j])at[x].push_back(j);else left--;}
 }
 if(left)return{}; // finish whatever relocation work is still open
 if(st==2){for(;ti<tr.size();ti++)for(auto&x:tr[ti])cx(x.first,x.second);for(int w:in)for(int x:part[w])un.push_back({x,w});e=f;} else if(st==1)for(int w:in)for(int x:part[w])un.push_back({x,w});
 for(auto&u:un)cx(u.first,u.second);
 B z=A[e];z[e]=!z[e]; V S; bool c1=z[e]; for(int i=1;i<m;i++){int x=(e+i)%m; if(c1)S.push_back(x); c1^=z[x];} // z+a_e as a sum of differences
 if(S.size()){vector<G>fo;V w=S;while(w.size()>1){V n;for(size_t i=0;i+1<w.size();i+=2){fo.push_back({w[i+1],w[i]});n.push_back(w[i]);}if(w.size()%2)n.push_back(w.back());w=n;} for(auto&x:fo)g.push_back(x);g.push_back({w[0],e});for(size_t i=fo.size();i--;)g.push_back(fo[i]);}
 q.clear();for(int i=0;i<m;i++)q.push_back((e+i)%m);p.clear();prefix(q,p);g.insert(g.end(),p.begin(),p.end()); for(int j=0;j<m;j++)g.push_back({(j-1+m)%m,m+j}); return g; }
int main(int c,char**v){ int m=atoi(v[1]),lo=atoi(v[2]),hi=atoi(v[3]),st=atoi(v[4]); int best=1e9,kl=0; vector<G> keep; auto T=clock();
 for(int l=lo;l<=min(hi,m-1);l+=st)for(double a:{1.0})for(int cc:{0,2})for(mode=0;mode<1;mode++)for(int e0:{l,l/2,1}){al=a;int K;auto g=build(m,l,cc,e0,K);if(g.empty())continue;int d=asap(g,2*m);if(d<best){best=d;keep=g;kl=l;printf("m=%d l=%d a=%.2f c=%d mode=%d e0=%d K=%d depth=%d cx=%zu %s\n",m,l,a,cc,mode,e0,K,d,g.size(),verify(g,m)?"ok":"BAD");fflush(stdout);} if((clock()-T)/CLOCKS_PER_SEC>LIM)goto end;}
 end: FILE*o=fopen(v[5],"w"); fprintf(o,"%d %d\n",m,kl);for(auto&x:keep)fprintf(o,"%d %d\n",x.first,x.second);fclose(o); }
