#include <bits/stdc++.h>
using namespace std;
struct Seg{int lo,hi,score;};
struct Opt{int v,q,score;double logZ;};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int n,M,K,Q,W,steps; uint64_t seed;double T0,T1,swapP;
 if(!(cin>>n>>M>>K>>Q>>W>>steps>>seed>>T0>>T1>>swapP))return 1;
 vector<int> v(n),q(n),menu(K),wt(M);vector<double> ts(M);
 for(auto &x:v)cin>>x;for(auto &x:q)cin>>x;for(auto &x:menu)cin>>x;for(int i=0;i<M;i++)cin>>ts[i]>>wt[i];
 int vmax=max(*max_element(menu.begin(),menu.end()),*max_element(v.begin(),v.end()));
 vector<vector<int>> phase(vmax+1),ord(vmax+1),sorted(vmax+1);
 vector<int> all=menu;all.insert(all.end(),v.begin(),v.end());sort(all.begin(),all.end());all.erase(unique(all.begin(),all.end()),all.end());
 for(int z:all){phase[z].resize(M);ord[z].resize(M);iota(ord[z].begin(),ord[z].end(),0); for(int j=0;j<M;j++){double x=z*ts[j];phase[z][j]=((int)llround((x-floor(x))*Q))%Q;} sort(ord[z].begin(),ord[z].end(),[&](int a,int b){return phase[z][a]<phase[z][b];});sorted[z].resize(M);for(int j=0;j<M;j++)sorted[z][j]=phase[z][ord[z][j]];}
 mt19937_64 rng(seed); uniform_real_distribution<double> U(0,1);
 auto mod=[&](int x){x%=Q;if(x<0)x+=Q;return x;};
 vector<int> count(M),pos(M),uncovered(M),used(vmax+1);iota(uncovered.begin(),uncovered.end(),0);iota(pos.begin(),pos.end(),0);int cost=accumulate(wt.begin(),wt.end(),0);
 auto change=[&](int j,int delta){
    int old=count[j];count[j]+=delta;
    if(old==0&&count[j]>0){int p=pos[j],last=uncovered.back();uncovered[p]=last;pos[last]=p;uncovered.pop_back();pos[j]=-1;cost-=wt[j];}
    else if(old>0&&count[j]==0){pos[j]=uncovered.size();uncovered.push_back(j);cost+=wt[j];}
 };
 auto update=[&](int z,int shift,int delta){int a=mod(-shift-W),b=mod(-shift+W);auto range=[&](int A,int B){auto l=lower_bound(sorted[z].begin(),sorted[z].end(),A),r=upper_bound(sorted[z].begin(),sorted[z].end(),B);for(auto it=l;it!=r;it++)change(ord[z][it-sorted[z].begin()],delta);};if(a<=b)range(a,b);else{range(a,Q-1);range(0,b);}};
 for(int i=0;i<n;i++){if(used[v[i]])return 2;used[v[i]]=1;update(v[i],q[i],1);}
 int init=cost,best=cost,beststep=0;vector<int> bv=v,bq=q;long long sweeps=0,swaps=0;
 vector<pair<int,int>> ev;vector<Seg> seg;
 auto choose=[&](int z,double temp)->Opt{
   ev.clear();seg.clear();int cur=0;
   for(int j:uncovered){int a=mod(-phase[z][j]-W),b=mod(-phase[z][j]+W);int w=wt[j];if(a<=b){ev.push_back({a,w});if(b+1<Q)ev.push_back({b+1,-w});}else{cur+=w;ev.push_back({a,w});if(b+1<Q)ev.push_back({b+1,-w});}}
   sort(ev.begin(),ev.end());int last=0,bestscore=-1;
   for(size_t k=0;k<ev.size();){int t=ev[k].first;if(t>last){seg.push_back({last,t-1,cur});bestscore=max(bestscore,cur);}while(k<ev.size()&&ev[k].first==t){cur+=ev[k].second;k++;}last=t;}
   if(last<Q){seg.push_back({last,Q-1,cur});bestscore=max(bestscore,cur);}
   double weight=0;for(auto &s:seg)weight+=(s.hi-s.lo+1)*exp((s.score-bestscore)/temp);
   double draw=U(rng)*weight;
   for(auto &s:seg){draw-=(s.hi-s.lo+1)*exp((s.score-bestscore)/temp);if(draw<=0){return {z,s.lo+int(rng()%uint64_t(s.hi-s.lo+1)),s.score,log(weight)+bestscore/temp};}}
   auto s=seg.back();return {z,s.lo,s.score,log(weight)+bestscore/temp};
 };
 for(int step=0;step<steps;step++){
    double frac=double(step)/max(1,steps-1);double T=T0*pow(T1/T0,frac);int i=rng()%n;int z=v[i];
    update(z,q[i],-1);used[z]=0;
    vector<Opt> opts;opts.push_back(choose(z,T));sweeps++;
    if(U(rng)<swapP){for(int j=0;j<5;j++){int w=menu[rng()%menu.size()];if(used[w]||w==z||any_of(opts.begin(),opts.end(),[&](Opt &o){return o.v==w;}))continue;opts.push_back(choose(w,T));sweeps++;}}
    double mz=-1e300;for(auto &o:opts)mz=max(mz,o.logZ);double zsum=0;for(auto &o:opts)zsum+=exp(o.logZ-mz);double draw=U(rng)*zsum;Opt sel=opts.back();for(auto &o:opts){draw-=exp(o.logZ-mz);if(draw<=0){sel=o;break;}}
    v[i]=sel.v;q[i]=sel.q;used[sel.v]=1;update(sel.v,sel.q,1);if(sel.v!=z)swaps++;
    if(cost<best){best=cost;beststep=step+1;bv=v;bq=q;if(!best)break;}
 }
 cout<<init<<" "<<best<<" "<<beststep<<" "<<sweeps<<" "<<swaps<<"\n";for(int x:bv)cout<<x<<" ";cout<<"\n";for(int x:bq)cout<<x<<" ";cout<<"\n";
}
