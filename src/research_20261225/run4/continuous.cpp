#include <bits/stdc++.h>
using namespace std;
using P=pair<double,double>;
struct Opt{int v;double s,cost;};
double R;const double EPS=2e-14;
double mod(double x){return x-floor(x);}
vector<P> gaps(const vector<int>&v,const vector<double>&s,int skip=-1,int skip2=-1){
 vector<P> a;int cap=0;for(int k:v)cap+=k+2;a.reserve(cap);
 for(int i=0;i<(int)v.size();i++)if(i!=skip&&i!=skip2){double z=s[i]; for(int k=0;k<=v[i]+1;k++){double l=(k-z-R)/v[i],u=(k-z+R)/v[i];if(l<=1&&u>=0)a.push_back({max(0.,l),min(1.,u)});}}
 sort(a.begin(),a.end());vector<P> b;double f=0;for(auto [l,u]:a){if(l>f+EPS)b.push_back({f,l});f=max(f,u);}if(f<1-EPS)b.push_back({f,1});return b;
}
double length(const vector<P>&g){double h=0;for(auto [a,b]:g)h+=b-a;return h;}
double overlap(double a,double b,double c,double d){return max(0.,min(b,d)-max(a,c));}
Opt fit(const vector<P>&g,int w,double prefer=0){
 vector<P> events;events.reserve(4*g.size()+1);double score=0,sl=0,all=0;
 auto ev=[&](double a,double x){double t=mod(a);if(t>EPS&&t<1-EPS)events.push_back({t,x});};
 auto inside=[&](double t,double a,double len){return mod(t-a)<len;};
 for(auto [a,b]:g){double L=(b-a)*w,A=mod(a*w);double full=floor(L),len=L-full;all+=(b-a);score+=full*2*R;
  if(len<1e-14)continue;
  double B=A+len;
  score+=overlap(A,B,0,R)+overlap(A,B,1-R,1);
  if(B>1)score+=overlap(A-1,B-1,0,R)+overlap(A-1,B-1,1-R,1);
  sl+=inside(mod(R+EPS),A,len)-inside(mod(-R+EPS),A,len);
  ev(A-R,1);ev(B-R,-1);ev(A+R,-1);ev(B+R,1);
 }
 sort(events.begin(),events.end());double best=score,center=0,prev=0;double pref=mod(-prefer);
 auto upd=[&](double c,double h){if(h>best+1e-13 || (abs(h-best)<=1e-13&&abs(mod(c-pref+.5)-.5)<abs(mod(center-pref+.5)-.5)))best=h,center=c;};
 for(size_t i=0;i<events.size();){double x=events[i].first; if(pref>=prev&&pref<=x)upd(pref,score+sl*(pref-prev));score+=sl*(x-prev);upd(x,score);double d=0;while(i<events.size()&&abs(events[i].first-x)<1e-13)d+=events[i++].second;sl+=d;prev=x;}
 if(pref>=prev)upd(pref,score+sl*(pref-prev));upd(1,score+sl*(1-prev));
 return {w,mod(-center),max(0.,all-best/w)};
}
vector<P> subtract(const vector<P>&g,int w,double s){
 vector<P> out;for(auto [a,b]:g){double f=a;int L=ceil(w*a+s-R),U=floor(w*b+s+R);for(int k=L;k<=U;k++){double l=(k-s-R)/w,u=(k-s+R)/w;if(l>f+EPS)out.push_back({f,min(l,b)});f=max(f,u);if(f>=b)break;}if(f<b-EPS)out.push_back({f,b});}return out;
}
long long fits=0,coords=0,pairs=0,accepted=0;
double polish(vector<int>&v,vector<double>&s,int rounds,mt19937_64& rng){
 double f=length(gaps(v,s));vector<int>ix(v.size());iota(ix.begin(),ix.end(),0);
 for(int j=0;j<rounds;j++){shuffle(ix.begin(),ix.end(),rng);double start=f;for(int i:ix){auto g=gaps(v,s,i);auto o=fit(g,v[i],s[i]);fits++;coords++;double check=length(subtract(g,v[i],o.s));if(check<f-1e-13){s[i]=o.s;f=check;}if(f<1e-13)return f;}if(start-f<1e-14)break;}
 return f;
}
int main(){int n,K,steps,rounds,B;uint64_t seed;double T;cin>>n>>K>>steps>>rounds>>B>>seed>>R>>T;vector<int>v(n),menu(K);vector<double>s(n);for(auto &x:v)cin>>x;for(auto &x:s)cin>>x;for(auto &x:menu)cin>>x;
 mt19937_64 rng(seed);uniform_real_distribution<double>U(0,1);auto bv=v;auto bs=s;double init=length(gaps(v,s)),f=polish(v,s,rounds,rng),best=f;bv=v;bs=s;
 vector<int>rank(n);iota(rank.begin(),rank.end(),0);
 for(int st=0;st<steps&&best>1e-13;st++){
  int i=rng()%n,j=rng()%n;sort(rank.begin(),rank.end(),[&](int a,int b){return v[a]>v[b];});
  if(U(rng)<.65)i=rank[rng()%min(8,n)];if(U(rng)<.45)j=rank[rng()%min(14,n)];if(i==j)j=(j+1)%n;
  auto g=gaps(v,s,i,j);set<int>used;for(int k=0;k<n;k++)if(k!=i&&k!=j)used.insert(v[k]);
  vector<Opt> beam;for(int w:menu)if(!used.count(w)){auto o=fit(g,w,w==v[i]?s[i]:w==v[j]?s[j]:0);fits++;beam.push_back(o);}
  sort(beam.begin(),beam.end(),[](Opt a,Opt b){return a.cost<b.cost;});if((int)beam.size()>B)beam.resize(B);
  double cand=1;vector<int> nv=v;vector<double> ns=s;
  for(auto a:beam){auto g2=subtract(g,a.v,a.s);for(int w:menu)if(w!=a.v&&!used.count(w)){auto b=fit(g2,w,w==v[i]?s[i]:w==v[j]?s[j]:0);fits++;if(b.cost<cand){cand=b.cost;nv[i]=a.v;nv[j]=b.v;ns[i]=a.s;ns[j]=b.s;}}}
  pairs++;double temp=T*pow(.08,double(st)/max(1,steps-1));if(cand<f+temp*3){cand=polish(nv,ns,rounds,rng);if(cand<f-1e-13||U(rng)<exp(min(0.,(f-cand)/max(temp,1e-14)))){v=nv;s=ns;f=cand;accepted++;}}
  if(f<best-1e-13){best=f;bv=v;bs=s;}
 }
 cout<<setprecision(17)<<init<<" "<<best<<" "<<fits<<" "<<coords<<" "<<pairs<<" "<<accepted<<"\n";for(int x:bv)cout<<x<<" ";cout<<"\n";for(double x:bs)cout<<x<<" ";cout<<"\n";
}
