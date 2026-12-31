// Second, independently indexed bidegree implementation.
// Build the equations by summing over directed quadruples at every base point.
// Store sparse products and reduce them a row at a time.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using Z=unsigned;
using Vec=vector<Z>;
using VS=vector<Vec>;
int p,n,h,d,dim;
Z q;
int pw(int x,int e,int m){
  int v=1;
  for(;e;e--)v=v*x%m;
  return v;
}
int primitive(int m){
  for(int a=2;a<m;a++){
    int z=a,i=1;
    while(z!=1)i++,z=z*a%m;
    if(i==m-1)return a;
  }
  throw logic_error("primitive");
}
int tr[7][500],itr[7][500];
using M=uint64_t;
M unit(int i){return 1ULL<<(4*i);}
using Poly=map<M,Z>;
array<vector<Poly>,6> eq;
void init(){
  for(auto &e:eq)e.clear();
  n=p-1;h=n/6;dim=d==1?7:6;
  if(p>=500||q>=5000||(q-1)%n||h%d)throw logic_error("bounds");
  int x0=primitive(p),w=pw(primitive(q),(q-1)/n,q);
  for(int i=0;i<dim;i++){
    tr[i][0]=itr[i][0]=(i==6);
    for(int k=0,x=1;k<n;k++,x=x*x0%p){
      int t=(i*h+(d==1?0:h/d))*k%n;
      tr[i][x]=i==6?0:pw(w,t,q);
      itr[i][x]=i==6?0:pw(w,n-t,q);
    }
  }
  for(int a=0;a<p;a++){
    if(a&&a<pw(a,p-2,p))continue;
    for(auto &e:eq)e.emplace_back();
    for(int i=0;i<dim;i++)for(int j=0;j<dim;j++)
    for(int k=0;k<dim;k++)for(int l=0;l<dim;l++){
      int weight=(12+i+j-k-l)%6;
      long long acc=0;
      for(int x=0;x<p;x++){
        int f=tr[i][x]*tr[j][(x+a+1)%p]%q;
        int g=itr[k][(x+a)%p]*itr[l][(x+1)%p]%q;
        if(a)acc+=f*g;
        else acc+=2*f*g-(tr[i][x]*tr[j][x]%q)*(itr[k][x]*itr[l][x]%q)*1LL;
      }
      M key=unit(i)+unit(j)+unit(k+7)+unit(l+7);
      auto& z=eq[weight].back()[key];
      z=(z+acc%q+q)%q;
    }
  }
}
using List=vector<M>;
array<List,6> mons(int A,int B){
  array<List,6> out;
  auto loop=[&](auto &&self,M z,int a,int b,int k,int w)->void{
    if(a){
      for(int i=k;i<dim;i++)self(self,z+unit(i),a-1,b,a==1?0:i,w+i);
    }else if(b){
      for(int i=k;i<dim;i++)self(self,z+unit(i+7),a,b-1,i,w+6-i);
    }else out[w%6].push_back(z);
  };
  loop(loop,0,A,B,0,0);
  return out;
}
int solve(List columns,const array<List,6>& fac,int weight){
  int N=columns.size();
  sort(columns.begin(),columns.end(),greater<M>());
  map<M,int> index;
  for(int i=0;i<N;i++)index.emplace(columns[i],i);
  VS piv(N);
  int rk=0;
  for(int u=0;u<6;u++)for(auto z:fac[u]){
    auto& set=eq[(weight+6-u)%6];
    vector<int> idx;
    for(auto [a,c]:set.front())idx.push_back(index.at(a+z));
    for(auto &poly:set){
      Vec row(N);
      int t=0;
      for(auto [a,c]:poly)row[idx[t++]]=c;
      int budget=0;
      for(int j=0;j<N;j++){
        Z alpha=row[j]%q;
        if(!alpha)continue;
        if(piv[j].empty()){
          Z norm=pw(alpha,q-2,q);
          for(int k=j;k<N;k++)row[k]=(row[k]%q*norm)%q;
          piv[j]=move(row);
          rk++;break;
        }
        Z factor=q-alpha;
        auto &v=piv[j];
        for(int k=j+1;k<N;k++)row[k]+=factor*v[k];
        if(++budget==128){
          for(int k=j+1;k<N;k++)row[k]%=q;
          budget=0;
        }
      }
      if(rk==N)return rk;
    }
  }
  return rk;
}
int main(){
  int A,B;
  while(cin>>p>>d>>q>>A>>B){
    init();
    auto top=mons(A,B),mult=mons(A-2,B-2);
    for(int t=0;t<6;t++){
      int rank=solve(top[t],mult,t);
      cout<<p<<" "<<d<<" "<<q<<" "<<A<<" "<<B<<" "<<t<<" "<<top[t].size()<<" "<<rank<<endl;
    }
  }
}
