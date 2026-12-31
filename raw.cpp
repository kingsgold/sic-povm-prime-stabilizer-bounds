// Independent leading-block audit: enumerate pair orbits, take unnormalised
// binomial sums for every ordering. No dependence on the Python implementation.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <stdexcept>
using namespace std;
using I=long long;
using V=vector<int>;
using Mat=vector<V>;
int p,h,n;
V F,G;
int mul(int a,int b){return I(a)*b%p;}
int power(int a,int e) {
  int b=1;
  for(;e;e>>=1,a=mul(a,a)) if(e&1)b=mul(a,b);
  return b;
}
void setup(int q){
  p=q;n=p-1;h=n/6;F.resize(p);G.resize(p);
  F[0]=1;
  for(int j=1;j<=n;j++)F[j]=mul(F[j-1],j);
  G[n]=power(F[n],p-2);
  for(int j=n;j;j--)G[j-1]=mul(G[j],j);
}
int C(int a,int b){
  if(b<0||b>a)return 0;
  return mul(F[a],mul(G[b],G[a-b]));
}
int rank_of(Mat a){
  int k=0;
  for(int j=0;j<int(a.at(0).size());j++){
    int t=k;
    while(t<int(a.size())&&!a[t][j]) t++;
    if(t==int(a.size()))continue;
    swap(a[k],a[t]);
    int scale=power(a[k][j],p-2);
    for(int i=k+1;i<int(a.size());i++){
      int f=mul(scale,a[i][j]);
      for(int l=j;l<int(a[i].size());l++)
        a[i][l]=(a[i][l]+p-mul(f,a[k][l]))%p;
    }
    if(++k==int(a.size())) break;
  }
  return k;
}
using Quad=array<int,4>;
array<vector<Quad>,4> parts(bool fixed) {
  array<vector<Quad>,4> out;
  for(int a=fixed;a<6;a++) for(int b=a;b<6;b++)
  for(int c=fixed;c<6;c++) for(int d=c;d<6;d++){
    if((a+b-c-d)%6||a+b<c+d||(a+b==c+d&&a<c))continue;
    int t=a+b==c+d?min({abs(a-c),abs(b-c),abs(a-d),abs(b-d)}):0;
    out.at(t).push_back({a,b,c,d});
  }
  return out;
}
// u is the r-exponent taken from (x+r)^(n-d), i-u that from
// (x+1+r)^b. The positive residual powers of x and x+1 must sum to 2n-i.
int coeff(int a,int b,int c,int d,int i,int D){
  I z=0;
  auto term=[&](int u) {
    int A=(a+n-d-u-1)%n+1, B=(b+n-c-i+u-1)%n+1;
    if(A+B!=2*n-i%n)return;
    z+=mul(mul(C(n-d,u),C(b,i-u)),C(B,n-A));
  };
  if(a+b>c+d) {
    int hi=a-d+i;
    i+=n;
    for(int u=a-d;u<=hi;u++)term(u);
  }else{
    if(a-d==D)for(int u=D;u<=i;u++)term(u);
    if(b-c==D&&D>0)for(int u=0;u<=i-D;u++)term(u);
  }
  return (p-z%p)%p;
}
Mat raw(int s,int m,int len){
  static auto fixed=parts(true), live=parts(false);
  Mat M;
  int D=m*h;
  for(auto q:(s?live:fixed)[m]){
    V v(len);
    // The other two orderings are identical after j -> -1-j-r.
    constexpr int a=0;
    for(int b=0;b<2;b++){
      for(int j=0;j<len;j++)
        v[j]=(v[j]+coeff(s+h*q[a],s+h*q[1-a],s+h*q[2+b],s+h*q[3-b],D+j,D))%p;
    }
    M.push_back(v);
  }
  if(!s||!m){
    V v(len);v[0]=1;M.push_back(v);
  }
  if(s)return M;
  for(int e:{1,-1}){
    if(!m){
      V v(len);for(int j=0;j<len;j++)v[j]=(e<0&&j%2?p-1:1);
      M.push_back(v);
    }
    for(int l=1;l<6;l++)for(int u=0;u<6;u++){
      int w=(12-u-l)%6;
      if(w<u || (u+l>6?0:u)!=m)continue;
      V v(len);
      for(int j=0;j<len;j++){
        int i=D+j;
        for(int k=0;k<2;k++){
          int a=(i+n-(k?w:u)*h)%n;
          int sign=e<0&&(a+k*l)%2?p-1:1;
          v[j]=(v[j]+mul(sign,C(l*h,a)))%p;
        }
      }
      M.push_back(v);
    }
  }
  return M;
}
int main(int argc,char**){
  vector<bool> prime(117770,true);
  for(int i=2;i*i<int(prime.size());i++)if(prime[i])
    for(int j=i*i;j<int(prime.size());j+=i)prime[j]=false;
  for(int q=31;q<=117769;q+=12)if(prime[q]){
    setup(q);
    bool final_mode=argc>1;
    for(int a=0;a<h;a++){
      if(a==0?q>69103:h%a!=0)continue;
      int s=final_mode&&a==1?2:a;
      cout<<p<<" "<<(a?h/a:1);
      if(final_mode)cout<<" "<<s;
      for(int m=0;m<4;m++){
        int k=s?array<int,4>{36,10,3,0}[m]:array<int,4>{45,15,6,1}[m];
        if(!k){cout<<" 0";continue;}
        auto M=raw(s,m,min(h,k+(final_mode?7:3)));
        if(int(M.size())!=k)throw logic_error("orbit count");
        cout<<" "<<rank_of(M);
      }
      cout<<"\n";
    }
  }
}
