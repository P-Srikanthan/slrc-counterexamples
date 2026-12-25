#include <bits/stdc++.h>
using namespace std;
struct I{double a,b,w;}; using P=pair<double,double>;
struct Opt{int v; double s,cost;}; double R;
const double EPS=1e-14;
double mod(double x){return x-floor(x);}
double overlap(double a,double b,double c,double d){return max(0.,min(b,d)-max(a,c));}
vector<I> gaps(const vector<int>&v,const vector<double>&s){vector<P> a;for(int i=0;i<(int)v.size();i++)for(int k=-1;k<=v[i]+1;k++){double l=(k-s[i]-R)/v[i],u=(k-s[i]+R)/v[i];if(l<=1&&u>=0)a.push_back({max(0.,l),min(1.,u)});}sort(a.begin(),a.end());vector<I>b;double f=0;for(auto [l,u]:a){if(l>f+EPS)b.push_back({f,l,1});f=max(f,u);}if(f<1-EPS)b.push_back({f,1,1});return b;}
double loss(const vector<I>&g){double x=0;for(auto a:g)x+=(a.b-a.a)*a.w;return x;}
Opt fit(const vector<I>&g,int w,double prefer){vector<P> events;events.reserve(4*g.size()+1);double score=0,sl=0,all=0;
 auto ev=[&](double a,double x){double t=mod(a);if(t>EPS&&t<1-EPS)events.push_back({t,x});};
 auto inside=[&](double t,double a,double len){return mod(t-a)<len;};
 for(auto x:g){double a=x.a,b=x.b,W=x.w;double L=(b-a)*w,A=mod(a*w),full=floor(L),len=L-full;all+=(b-a)*W;score+=full*2*R*W;
  if(len<EPS)continue;double B=A+len;
  score+=W*(overlap(A,B,0,R)+overlap(A,B,1-R,1));if(B>1)score+=W*(overlap(A-1,B-1,0,R)+overlap(A-1,B-1,1-R,1));
  sl+=W*(inside(mod(R+EPS),A,len)-inside(mod(-R+EPS),A,len));
  ev(A-R,W);ev(B-R,-W);ev(A+R,-W);ev(B+R,W);
 }
 sort(events.begin(),events.end());double best=score,center=0,prev=0,pref=mod(-prefer);
 auto upd=[&](double c,double h){if(h>best+1e-13||(abs(h-best)<=1e-13&&abs(mod(c-pref+.5)-.5)<abs(mod(center-pref+.5)-.5))){best=h;center=c;}};
 for(size_t i=0;i<events.size();){double x=events[i].first;if(pref>=prev&&pref<=x)upd(pref,score+sl*(pref-prev));score+=sl*(x-prev);upd(x,score);double d=0;while(i<events.size()&&abs(events[i].first-x)<EPS)d+=events[i++].second;sl+=d;prev=x;}
 if(pref>=prev)upd(pref,score+sl*(pref-prev));upd(1,score+sl*(1-prev));return {w,mod(-center),max(0.,all-best/w)};
}
vector<I> sub(const vector<I>&g,int w,double s){vector<I>o;for(auto q:g){double f=q.a;int L=ceil(w*q.a+s-R),U=floor(w*q.b+s+R);for(int k=L;k<=U;k++){double l=(k-s-R)/w,u=(k-s+R)/w;if(l>f+EPS)o.push_back({f,min(l,q.b),q.w});f=max(f,u);if(f>=q.b)break;}if(f<q.b-EPS)o.push_back({f,q.b,q.w});}return o;}
struct State{vector<int>v;vector<double>s;vector<I>g;double score;};
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);int n,K,M,B,mode;uint64_t seed;cin>>n>>K>>M>>B>>mode>>seed>>R;vector<int>v(n-K),menu(M);vector<double>s(n-K);for(auto&x:v)cin>>x;for(auto&x:s)cin>>x;for(auto&x:menu)cin>>x;mt19937_64 rng(seed);
 auto g=gaps(v,s);vector<double>width;for(auto q:g)width.push_back(q.b-q.a);sort(width.begin(),width.end());double md=width.empty()?1:width[width.size()/2];for(auto&x:g)x.w=mode==0?1:1+min(8.,md/max(1e-15,x.b-x.a));
 double initial=loss(g);vector<State>beam={{v,s,g,initial}};long long fits=0,expanded=0;vector<double>costs;
 for(int k=0;k<K;k++){vector<State>next;for(auto&st:beam){vector<Opt>os;unordered_set<int>used(st.v.begin(),st.v.end());for(int w:menu)if(!used.count(w)){os.push_back(fit(st.g,w,double(rng()%4)/4));fits++;}
 sort(os.begin(),os.end(),[](auto a,auto b){return a.cost<b.cost;});if((int)os.size()>B*3)os.resize(B*3);
 for(auto a:os){auto h=sub(st.g,a.v,a.s);auto v=st.v;auto s=st.s;v.push_back(a.v);s.push_back(a.s);double c=loss(h);next.push_back({move(v),move(s),move(h),c});expanded++;}}
 sort(next.begin(),next.end(),[](auto&a,auto&b){return a.score<b.score;});beam.clear();set<vector<int>>seen;for(auto&x:next){auto p=x.v;sort(p.begin(),p.end());if(seen.insert(p).second){beam.push_back(move(x));if((int)beam.size()>=B)break;}}if(beam.empty())return 2;costs.push_back(beam[0].score);
 }
 cout<<setprecision(17)<<initial<<" "<<fits<<" "<<expanded<<" "<<beam.size()<<"\n";for(double x:costs)cout<<x<<" ";cout<<"\n";for(auto&x:beam){cout<<x.score<<"\n";for(int w:x.v)cout<<w<<" ";cout<<"\n";for(double q:x.s)cout<<q<<" ";cout<<"\n";}
}
