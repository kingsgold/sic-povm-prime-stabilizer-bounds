// Normalised series (3), (4), graded by initial r-degree.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using ll=long long;
using V=vector<int>;
int p,h;
V inv;
int prod(int a,int b){return (ll)a*b%p;}
struct System {
  int L;
  vector<V> basis;
  int count=0, rank=0;
  System(int len):L(len),basis(L){}
  void add(V v){
    count++;
    for(int j=0;j<L;j++)if(v[j]){
      if(basis[j].empty()){
        int d=inv[v[j]];
        for(int i=j;i<L;i++)v[i]=prod(v[i],d);
        basis[j]=move(v);
        rank++;return;
      }
      for(int i=j+1;i<L;i++)
        v[i]=(v[i]+p-prod(v[j],basis[j][i]))%p;
    }
  }
};
void accumulate_series(V &v,int a,int b,int D,int E,int scale){
  int L=v.size();
  V u(L,1),w(L,1);
  int f=1;
  for(int i=0;i<L;i++){
    if(i){
      u[i]=prod(prod(u[i-1],(a+i)%p),prod(inv[i],inv[D+i]));
      w[i]=prod(prod(w[i-1],(b+p+1-i)%p),prod(inv[i],inv[E+i]));
      f=prod(f,scale+i);
    }
    ll sum=0;
    for(int j=0;j<=i;j++)sum+=(ll)u[j]*w[i-j];
    v[i]=(v[i]+prod(f,sum%p))%p;
  }
}
int block(int m,int s,int K){
  int L=min(h,K+7);
  System mat(L);
  if(!m||!s){
    V w(L);w.front()=1;mat.add(w);
  }
  for(int k=0;k<4;k++)for(int x=int(s==0);x<6;x++)
  for(int y=x+k;y<=min(5,x+6-k);y++){
    if(!s&&(y+k)%6==0)continue;
    bool wrap=y+k>=6;
    if((wrap?0:k)!=m)continue;
    V row(L);
    if(wrap){
      for(int a:{x+k,y})for(int e:{x,y+k-6}){
        int D=h*(a-e);
        accumulate_series(row,s+a*h,s+(x+y+k-6-e)*h,D,p-1-D,0);
      }
    }else accumulate_series(row,s+(x+k)*h,s+y*h,k*h,k*h,k*h);
    mat.add(row);
  }
  if(!s){
    for(int sign:{1,p-1}){
      if(!m){
        V row(L,1);
        for(int i=1;i<L;i+=2)row[i]=sign;
        mat.add(row);
      }
      for(int v=1;v<6&&v<=6-2*m;v++){
        auto bin=[&](int w){
          V t(L,1);
          for(int j=1;j<L;j++)
            t[j]=prod(prod(t[j-1],sign),prod((v-w)*h+1-j,inv[w*h+j]));
          return t;
        };
        mat.add(bin(0));
        if(!m)for(int w=1;2*w<=v;w++){
          V t=bin(w),u=bin(v-w);
          for(int j=0;j<L;j++)t[j]=(t[j]+u[j])%p;
          mat.add(t);
        }
      }
    }
  }
  if(mat.count!=K)throw logic_error("dimension");
  return mat.rank;
}
bool prime(int n){
  for(int t=2;t*t<=n;t++)if(n%t==0)return false;
  return true;
}
int main(){
  for(p=31;p<=117769;p+=12)if(prime(p)){
    h=(p-1)/6;
    inv.assign(p,1);
    for(int i=2;i<p;i++)inv[i]=p-prod(p/i,inv[p%i]);
    for(int d=1;d<=h;d++)if(h%d==0&&(d>1||p<=69103)){
      int s=d==1?0:d==h?2:h/d;
      if(s&&gcd(s,h)*d!=h)throw logic_error("order");
      cout<<p<<" "<<d<<" "<<s;
      auto sizes=s?array<int,4>{36,10,3,0}:array<int,4>{45,15,6,1};
      for(int m=0;m<4;m++)cout<<" "<<block(m,s,sizes[m]);
      cout<<"\n";
    }
  }
}
