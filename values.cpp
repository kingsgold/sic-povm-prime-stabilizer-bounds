// Independent check on the original value rows, with the largest primitive roots.
#include <algorithm>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
using V=vector<int>;
using Matrix=vector<V>;
int powmod(int x,int e,int p){
  int y=1;
  for(int i=0;i<e;i++)y=y*x%p;
  return y;
}
int order(int x,int p){
  int i=1,y=x;
  while(y!=1){y=y*x%p;i++;}
  return i;
}
int generator(int p){
  for(int x=p-1;x>0;x--)if(order(x,p)==p-1)return x;
  throw logic_error("root");
}
int rankof(Matrix M,int q){
  int rank=0;
  for(size_t j=0;j<M.at(0).size();j++){
    size_t i=rank;
    while(i<M.size()&&!M[i][j])i++;
    if(i==M.size())continue;
    swap(M[i],M[rank]);
    for(i=rank+1;i<M.size();i++){
      int a=M[i][j],b=M[rank][j];
      for(size_t k=j;k<M[i].size();k++)
        M[i][k]=(M[i][k]*b+(q-a)*M[rank][k])%q;
    }
    if(++rank==int(M.size()))break;
  }
  return rank;
}
int main(){
  int p,d,q;
  while(cin>>p>>d>>q){
    if(q>20000||p>1100||q<2)throw logic_error("range");
    int n=p-1,h=n/6;
    for(int a=2;a*a<=q;a++)if(q%a==0)throw logic_error("prime");
    if((q-1)%n||h%d)throw logic_error("order");
    int z=powmod(generator(q),(q-1)/n,q);
    int g=generator(p);
    Matrix T(n,V(p));
    for(int j=0,u=1;j<n;j++,u=u*g%p){
      int c=powmod(z,j,q);
      for(int a=0,x=1;a<n;a++,x=x*c%q)T[a][u]=x;
    }
    Matrix M;
    int start=d==1, s=start?0:h/d;
    for(int a=start;a<6;a++)for(int b=a;b<6;b++)
    for(int c=start;c<6;c++)for(int e=c;e<6;e++){
      if((a+b-c-e)%6||a+b<c+e||(a+b==c+e&&b>e))continue;
      V row(n);
      for(int r=1;r<=n;r++){
        long long sum=0;
        for(int x=0;x<p;x++){
          int A=(x+1+r)%p,B=(x+1)%p,D=(x+r)%p;
          auto &u=T[s+a*h],&v=T[s+b*h],&w=T[n-s-c*h],&y=T[n-s-e*h];
          int f=(u[x]*v[A]+v[x]*u[A])%q;
          int t=(w[B]*y[D]+y[B]*w[D])%q;
          sum+=f*t;
        }
        row[r-1]=sum%q;
      }
      M.push_back(row);
    }
    M.emplace_back(n,1);
    if(start){
      M.emplace_back(n,0);M.back().front()=1;
      M.emplace_back(n,0);M.back().back()=1;
      for(int sign:{1,-1})for(int a=0;a<6;a++)for(int b=0;b<6;b++){
        int c=(12-a-b)%6;
        if(c>a||(!b&&(!a||sign<0)))continue;
        V row(n);
        for(int i=1;i<=n;i++){
          int B=T[b*h][(p+1+sign*i)%p];
          int coeff=T[a*h][i]+(sign<0&&b%2?q-T[c*h][i]:T[c*h][i]);
          row[i-1]=(!b?1:B)*coeff%q;
        }
        M.push_back(row);
      }
    }
    if(int(M.size())!=(start?67:49))throw logic_error("columns");
    cout<<p<<" "<<d<<" "<<q<<" "<<rankof(M,q)<<endl;
  }
}
