#include <bits/stdc++.h>
using namespace std; using U=uint64_t;
struct Opt{int v,p;vector<int> pts;vector<U> bits;};
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);
 int n,L,Q,M,it,seed;double r;cin>>n>>L>>Q>>M>>it>>seed>>r;
 vector<double>t(L);vector<int>w(L);for(int i=0;i<L;i++)cin>>t[i]>>w[i];
 vector<int>iv(n),ip(n);for(int&i:iv)cin>>i;for(int&i:ip)cin>>i;
 vector<int>menu(M);for(int&i:menu)cin>>i;
 mt19937 rng(seed);int B=(L+63)/64;vector<Opt>o;vector<vector<int>>hit(L);map<pair<int,int>,int> ids;
 auto add=[&](int v,int p){int k=o.size();if(ids.count({v,p}))return;ids[{v,p}]=k;Opt a{v,p,{},vector<U>(B)};for(int j=0;j<L;j++){double x=v*t[j]+double(p)/Q;x-=round(x);if(abs(x)<=r){a.pts.push_back(j);a.bits[j/64]|=1ULL<<(j%64);hit[j].push_back(k);}}o.push_back(move(a));};
 // Mix uniform phases and phase events anchored to high-priority points.
 for(int v:menu){for(int p=0;p<Q;p+=max(1,Q/128))add(v,p);for(int j=0;j<L;j++)if(w[j]>1){int p=((int)llround(-v*t[j]*Q)%Q+Q)%Q;add(v,p);}}
 for(int i=0;i<n;i++)add(iv[i],ip[i]);
 vector<int>sel(n),best,counts(L);vector<int> loc(*max_element(menu.begin(),menu.end())+1,-1);vector<U>zero(B),one(B),critical(B);for(int j=0;j<L;j++)if(w[j]>1)critical[j/64]|=1ULL<<(j%64);
 for(int i=0;i<n;i++){sel[i]=ids[{iv[i],ip[i]}];loc[iv[i]]=i;for(int j:o[sel[i]].pts)counts[j]++;}
 auto rebuild=[&](){fill(zero.begin(),zero.end(),0);fill(one.begin(),one.end(),0);int cost=0;for(int j=0;j<L;j++){if(!counts[j]){zero[j/64]|=1ULL<<(j%64);cost+=w[j];}else if(counts[j]==1)one[j/64]|=1ULL<<(j%64);}return cost;};
 int cost=rebuild(),bc=cost,init=cost,accepted=0,swaps=0,escape=0;best=sel;
 auto score=[&](int z,int k){int a=0;auto&x=o[sel[z]].bits;auto&y=o[k].bits;for(int b=0;b<B;b++){U gain=zero[b]&y[b],loss=one[b]&x[b]&~y[b];a+=__builtin_popcountll(loss)-__builtin_popcountll(gain);a+=3*(__builtin_popcountll(loss&critical[b])-__builtin_popcountll(gain&critical[b]));}return a;};
 for(int step=0;step<it&&cost;step++){
  vector<int>bad;for(int j=0;j<L;j++)if(!counts[j])bad.push_back(j);if(bad.empty())break;
  int j=bad[rng()%bad.size()];for(int q=0;q<3;q++){int h=bad[rng()%bad.size()];if(w[h]>w[j])j=h;}
  if(hit[j].empty())continue;
  // Rank removable runners by unique point cost. Include random removals, not just greedy.
  vector<pair<int,int>>rank;
  for(int i=0;i<n;i++){int loss=0;auto&x=o[sel[i]].bits;for(int b=0;b<B;b++){U h=x[b]&one[b];loss+=__builtin_popcountll(h)+3*__builtin_popcountll(h&critical[b]);}rank.push_back({loss,i});}
  partial_sort(rank.begin(),rank.begin()+min(n,5),rank.end());
  int bz=-1,bk=-1,bd=INT_MAX;int ns=min((int)hit[j].size(),32);
  for(int h=0;h<ns;h++){int k=hit[j][rng()%hit[j].size()];int p=loc[o[k].v];if(p>=0){if(sel[p]==k)continue;int d=score(p,k);if(d<bd){bd=d;bz=p;bk=k;}}else{for(int a=0;a<7;a++){int z=a<5?rank[a].second:rng()%n;int d=score(z,k);if(d<bd){bd=d;bz=z;bk=k;}}}}
  if(bz<0)continue;
  double T= (step%1200<300)?2.5:0.7; if(step%1200==0&&step>0&&cost>bc+8){sel=best;fill(counts.begin(),counts.end(),0);fill(loc.begin(),loc.end(),-1);for(int i=0;i<n;i++){loc[o[sel[i]].v]=i;for(int h:o[sel[i]].pts)counts[h]++;}cost=rebuild();escape++;continue;}
  if(bd<=0||generate_canonical<double,32>(rng)<exp(-bd/T)){int old=sel[bz];for(int h:o[old].pts)counts[h]--;for(int h:o[bk].pts)counts[h]++;loc[o[old].v]=-1;loc[o[bk].v]=bz;sel[bz]=bk;cost=rebuild();accepted++;swaps+=o[old].v!=o[bk].v;if(cost<bc){bc=cost;best=sel;}}
 }
 cout<<init<<" "<<bc<<" "<<o.size()<<" "<<accepted<<" "<<swaps<<" "<<escape<<"\n";for(int k:best)cout<<o[k].v<<" ";cout<<"\n";for(int k:best)cout<<o[k].p<<" ";cout<<"\n";
}
