#define main continuous_main
#include "continuous.cpp"
#undef main
int main(){int n,m,K,B,rounds;uint64_t seed;cin>>n>>m>>K>>B>>rounds>>seed>>R;vector<int>v(m),menu(K);vector<double>s(m);for(int &x:v)cin>>x;for(double &x:s)cin>>x;for(int &x:menu)cin>>x;mt19937_64 rng(seed);
 struct Node{vector<int>v;vector<double>s;double f;};vector<Node>beam{{v,s,length(gaps(v,s))}};long long trials=0;
 while((int)beam.front().v.size()<n){vector<Node>next;
  for(auto &z:beam){auto g=gaps(z.v,z.s);set<int>used(z.v.begin(),z.v.end());vector<Opt>opts;for(int w:menu)if(!used.count(w)){opts.push_back(fit(g,w));trials++;}sort(opts.begin(),opts.end(),[](Opt a,Opt b){return a.cost<b.cost;});if(opts.size()>size_t(B))opts.resize(B);
   for(auto a:opts){Node u=z;u.v.push_back(a.v);u.s.push_back(a.s);u.f=a.cost;next.push_back(move(u));}}
  sort(next.begin(),next.end(),[](Node a,Node b){return a.f<b.f;});if(next.size()>size_t(B*2))next.resize(B*2);
  for(auto &u:next)u.f=polish(u.v,u.s,rounds,rng);sort(next.begin(),next.end(),[](Node a,Node b){return a.f<b.f;});if(next.size()>size_t(B))next.resize(B);beam=move(next);
 }
 cout<<beam.size()<<" "<<trials<<" "<<fits<<"\n";for(auto &z:beam){cout<<setprecision(17)<<z.f<<"\n";for(int x:z.v)cout<<x<<" ";cout<<"\n";for(double x:z.s)cout<<setprecision(17)<<x<<" ";cout<<"\n";}
}
