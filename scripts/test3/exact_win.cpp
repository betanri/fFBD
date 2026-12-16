// exact_win.cpp SEED DRAWS: exact answer (importance sampling, independent draws, no MCMC) for small cases WITH fossil age windows.
// Same method as fFBD_nni_wt/scripts/revbayes_moves/exact.cpp (test 3b), extended to windows: in each draw every fossil age is drawn
// uniformly in its window (this proposal density cancels the uniform window prior), then the fossils are added from the youngest
// to the oldest, so every tree is made in exactly one way. Living tree (((A,B),C),(D,E)), root fixed at 20; lambda 0.1, mu 0.05,
// psi 0.05, rho 0.5 (or the third argument). Output: case, quantity, exact mean, Monte Carlo SE (50 batches).
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <random>
#include <array>
#include <algorithm>
using namespace std; typedef unsigned U;
const double lam=.1,mu=.05,psi=.05,T=20; double rho=.5; double A,B; const int G=20000; vector<double> cum(G+1);
double D(double t){double e=exp(-A*t),q=1+B+e*(1-B);return 4*e/(q*q);} double E(double t){double e=exp(-A*t);return (lam+mu+psi-A*(1+B-e*(1-B))/(1+B+e*(1-B)))/(2*lam);}
double I(double t){double x=t/T*G;int i=min(G-1,(int)x);return cum[i]+(x-i)*(cum[i+1]-cum[i]);}
double inv(double c){int lo=0,hi=G;while(hi-lo>1){int m=(lo+hi)/2;(cum[m]<=c?lo:hi)=m;}return (lo+(c-cum[lo])/(cum[hi]-cum[lo]))*T/G;}
struct N{double a;U s;int p,c0,c1;};
struct Case{string n; vector<string> fn; vector<double> lo,hi; vector<pair<U,U>> k;};   // constraints: living mask, fossil mask (bit 5+i)
int main(int c,char**v){ if(c>3) rho=atof(v[3]); A=sqrt((lam-mu-psi)*(lam-mu-psi)+4*lam*psi);B=((2*rho-1)*lam+mu+psi)/A; for(int i=0;i<G;i++)cum[i+1]=cum[i]+T/G/6*(D(i*T/G)+4*D((i+.5)*T/G)+D((i+1)*T/G));
 const U a=1,b=2,cc=4,d=8,e=16; auto F=[](initializer_list<int>l){U m=0;for(int i:l)m|=1u<<(5+i);return m;};
 vector<Case> X={
  {"four_pt",{"F1","F2","F3","F4"},{5,7,12,3},{5,7,12,3},{{a|b|cc,F({0,1,2,3})}}},   // check: must give exact.tsv of test 3b (case four)
  {"four_win",{"F1","F2","F3","F4"},{3,5,10,1},{7,9,14,5},{{a|b|cc,F({0,1,2,3})}}},
  {"six_win",{"F1","F2","F3","F4","F5","F6"},{3,5,10,1,4,6},{7,9,14,5,8,10},{{a|b|cc,F({0,1,2,3})},{d|e,F({4,5})}}}};
 mt19937_64 g(atoi(v[1])); uniform_real_distribution<double> u(0,1); long M=atol(v[2]);
 for(auto&x:X){ const int BT=50; int nf=x.fn.size(), NQ=4+nf; vector<vector<double>> bt(BT,vector<double>(NQ+1,0.0)); double s2=0,s1=0;
  for(long r=0;r<M;r++){ double ABC=T*u(g),AB=ABC*u(g),DE=T*u(g); double w=ABC*D(ABC)*D(AB)*D(DE);
   vector<double> fa(nf); for(int f=0;f<nf;f++) fa[f]=x.lo[f]+u(g)*(x.hi[f]-x.lo[f]);
   vector<int> ord(nf); for(int f=0;f<nf;f++) ord[f]=f; sort(ord.begin(),ord.end(),[&](int i,int j){return fa[i]<fa[j];});
   vector<N> t={{0,a,-1,-1,-1},{0,b,-1,-1,-1},{0,cc,-1,-1,-1},{0,d,-1,-1,-1},{0,e,-1,-1,-1}}; auto J=[&](double ag,int i,int j){t.push_back({ag,t[i].s|t[j].s,-1,i,j});int k=t.size()-1;t[i].p=t[j].p=k;return k;};
   int q=J(AB,0,1);q=J(ABC,q,2);int z=J(DE,3,4);J(T,q,z); U in=31; int nsa=0;
   for(int f:ord){ U bit=1u<<(5+f); double af=fa[f]; vector<int> ok;
    for(int i=0;i<(int)t.size();i++){ if(t[i].p<0||t[t[i].p].a<=af)continue; bool good=true;
     for(auto&k:x.k){U m=(k.first|k.second)&in; bool sub=(t[i].s&~m)==0; if(k.second&bit){if(!sub)good=false;} else if(sub&&t[i].s!=m)good=false;} if(good)ok.push_back(i);}
    double cf=psi*E(af)/D(af)*2*lam,W=0; vector<double> w1,w2; for(int i:ok){double lo=max(af,t[i].a),hi=t[t[i].p].a;w1.push_back(t[i].a<af?psi:0);w2.push_back(cf*(I(hi)-I(lo)));W+=w1.back()+w2.back();}
    w*=W; if(W<=0){w=0;break;} double y=u(g)*W; int k=0;bool sa=false;double p=af; for(;k<(int)ok.size();k++){if(y<w1[k]){sa=true;break;}y-=w1[k];if(y<w2[k])break;y-=w2[k];} if(k==(int)ok.size())k--;
    int i=ok[k]; if(!sa){double lo=max(af,t[i].a);p=inv(I(lo)+min(y,w2[k])/cf);} else nsa++;
    int pa=t[i].p; t.push_back({af,bit,-1,-1,-1});int tf=t.size()-1; t.push_back({p,t[i].s|bit,pa,i,tf});int nn=t.size()-1; (t[pa].c0==i?t[pa].c0:t[pa].c1)=nn;t[i].p=t[tf].p=nn; for(int j=pa;j>=0;j=t[j].p)t[j].s|=bit; in|=bit; }
   int k=r*BT/M; auto&y=bt[k]; y[0]+=w; y[1]+=w*AB; y[2]+=w*ABC; y[3]+=w*DE; y[4]+=w*nsa; for(int f=0;f<nf;f++) y[5+f]+=w*fa[f]; s1+=w;s2+=w*w; }
  vector<string> nm={"","age_AB","age_ABC","age_DE","num_samp_anc"}; for(auto&f:x.fn) nm.push_back("age_"+f);
  for(int j=1;j<=NQ;j++){double S=0,W=0;for(auto&y:bt){S+=y[j];W+=y[0];}double m=S/W,va=0;for(auto&y:bt)va+=(y[j]/y[0]-m)*(y[j]/y[0]-m);printf("%s\t%s\t%.5f\t%.5f\n",x.n.c_str(),nm[j].c_str(),m,sqrt(va/(BT-1)/BT));}
  fprintf(stderr,"%s effective draws %.0f\n",x.n.c_str(),s1*s1/s2); } }
