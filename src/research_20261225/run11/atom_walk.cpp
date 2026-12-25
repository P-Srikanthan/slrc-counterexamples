#include <bits/stdc++.h>
using namespace std;using U=uint64_t;
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);
 int n,M,L,it,seed;cin>>n>>M>>L>>it>>seed;vector<int>v(M),sel(n),orig(n);for(int&i:v)cin>>i;for(int&i:sel)cin>>i;orig=sel;
 int B=(L+63)/64;vector<vector<int>>rows(L),col(M);vector<vector<U>>bits(M,vector<U>(B));for(int j=0;j<L;j++){int k;cin>>k;for(int q=0;q<k;q++){int i;cin>>i;rows[j].push_back(i);col[i].push_back(j);bits[i][j/64]|=1ULL<<(j%64);}}
 mt19937 rng(seed);vector<int>loc(*max_element(v.begin(),v.end())+1,-1),count(L);vector<U>zero(B),one(B),heavy(B);vector<int>tabu(M);vector<int>best;int init=0,bc=INT_MAX,accepted=0,swaps=0,changes=0,restarts=0,stale=0;
 auto refresh=[&](){fill(zero.begin(),zero.end(),0);fill(one.begin(),one.end(),0);int cost=0;for(int j=0;j<L;j++){if(count[j]==0){zero[j/64]|=1ULL<<(j%64);cost++;}else if(count[j]==1)one[j/64]|=1ULL<<(j%64);}return cost;};
 auto reset=[&](){fill(count.begin(),count.end(),0);fill(loc.begin(),loc.end(),-1);for(int i=0;i<n;i++){assert(loc[v[sel[i]]]<0);loc[v[sel[i]]]=i;for(int j:col[sel[i]])count[j]++;}return refresh();};
 int cost=reset();init=bc=cost;best=sel;
 auto move_delta=[&](int rem,int add){int d=0;auto &x=bits[sel[rem]],&y=bits[add];for(int b=0;b<B;b++){U g=zero[b]&y[b],l=one[b]&x[b]&~y[b];d+=__builtin_popcountll(l)-__builtin_popcountll(g)+3*(__builtin_popcountll(l&heavy[b])-__builtin_popcountll(g&heavy[b]));}return d;};
 for(int step=0;step<it&&bc>0;step++){
  vector<int>bad;for(int b=0;b<B;b++){U h=zero[b];while(h){int z=__builtin_ctzll(h);bad.push_back(b*64+z);h&=h-1;}}
  if(bad.empty())break;int t=bad[rng()%bad.size()];
  if(stale%80==79){for(int b=0;b<B;b++)heavy[b]|=zero[b];changes++;}
  if(stale>450&&stale%451==0){sel=best;cost=reset();fill(heavy.begin(),heavy.end(),0);restarts++;}
  vector<pair<int,int>>r;for(int i=0;i<n;i++){int q=0;for(int b=0;b<B;b++){U h=one[b]&bits[sel[i]][b];q+=__builtin_popcountll(h)+3*__builtin_popcountll(h&heavy[b]);}r.push_back({q,i});}
  partial_sort(r.begin(),r.begin()+min(6,n),r.end());
  int br=-1,ba=-1,bd=INT_MAX;auto cand=rows[t];shuffle(cand.begin(),cand.end(),rng);if(cand.size()>40)cand.resize(40);
  for(int a:cand){int i=loc[v[a]];if(i>=0){if(sel[i]==a)continue;int d=move_delta(i,a);if(tabu[a]>step&&d>=0)continue;if(d<bd){bd=d;br=i;ba=a;}}else{for(int z=0;z<8;z++){int i=z<6?r[z].second:rng()%n;int d=move_delta(i,a);if(tabu[a]>step&&d>=0)continue;if(d<bd){bd=d;br=i;ba=a;}}}}
  if(br<0){fill(tabu.begin(),tabu.end(),0);continue;}
  int old=sel[br];for(int j:col[old])count[j]--;for(int j:col[ba])count[j]++;loc[v[old]]=-1;loc[v[ba]]=br;sel[br]=ba;cost=refresh();tabu[old]=step+7+rng()%9;accepted++;swaps+=v[old]!=v[ba];
  if(cost<bc){bc=cost;best=sel;stale=0;}else stale++;
 }
 cout<<init<<" "<<bc<<" "<<accepted<<" "<<swaps<<" "<<changes<<" "<<restarts<<"\n";for(int x:best)cout<<x<<" ";cout<<"\n";
}
