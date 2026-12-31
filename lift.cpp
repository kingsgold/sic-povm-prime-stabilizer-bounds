// Projective bidegree lifting over a split prime q. No floating point.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>
using namespace std;
using U=uint32_t;
using V=vector<U>;
using Mat=vector<V>;
int p,h,n,s,r; U q;
int power(int a,int b,int m) {
  int z=1;
  while(b){if(b%2)z=z*a%m;a=a*a%m;b/=2;}
  return z;
}
bool prime(int x){
  if(x<2)return false;
  for(int i=2;i*i<=x;i++)if(x%i==0)return false;
  return true;
}
int root(int m){
  for(int t=2;t<m;t++){
    int j=1,z=t;
    while(z!=1)z=z*t%m,j++;
    if(j==m-1)return t;
  }
  throw logic_error("field");
}
Mat X,Y;
void init(int P,int d,int split){
  p=P;n=p-1;h=n/6;s=d==1?0:h/d;r=s?6:7;
  if(!prime(p)||p%12!=7||h%d)throw logic_error("orders");
  q=split;
  if(!q){q=n+1;while(q==U(p)||!prime(q))q+=n;}
  if(!prime(q)||(q-1)%n||q>=8192)throw logic_error("splitting");
  X=Y=Mat(r,V(p));
  int g=root(p),w=power(root(q),(q-1)/n,q);
  if(!s)X[6][0]=Y[6][0]=1;
  int z=1;
  for(int k=0;k<n;k++){
    for(int a=0;a<6;a++){
      int t=(s+h*a)*k%n;
      X[a][z]=power(w,t,q);
      Y[a][z]=power(w,n-t,q);
    }
    z=z*g%p;
  }
}
int rk(Mat& rows,int cols){
  // Pivot normalisation and delayed reduction. Each update adds <q^2.
  int rank=0,batch=int(4000000000u/q/q),count=0;
  for(int j=0;j<cols;j++){
    int i=rank;
    while(i<int(rows.size())&&rows[i][j]%q==0)i++;
    if(i==int(rows.size()))continue;
    swap(rows[i],rows[rank]);
    U* z=rows[rank].data();
    U mul=power(z[j]%q,q-2,q);
    for(int t=j;t<cols;t++)z[t]=(z[t]%q*mul)%q;
    rank++;
    bool reduce=++count==batch;
    for(int l=rank;l<int(rows.size());l++){
      U* y=rows[l].data();
      U a=y[j]%q;
      if(a){
        a=q-a;
        for(int b=j+1;b<cols;b++)y[b]+=a*z[b];
      }
      if(reduce)for(int b=j+1;b<cols;b++)y[b]%=q;
    }
    if(reduce)count=0;
  }
  return rank;
}
struct Mono{int bits,wt;};
void list_monos(vector<Mono>& dst,int deg,int minidx=0,int bits=0,int wt=0){
  if(!deg){dst.push_back({bits,wt%6});return;}
  for(int j=minidx;j<r;j++)list_monos(dst,deg-1,j,bits+(1<<(4*j)),wt+j);
}
using Bideg=vector<pair<int,int>>;
Bideg monomials(int A,int B,int t){
  vector<Mono> a,b;
  list_monos(a,A);
  list_monos(b,B);
  Bideg ret;
  for(auto x:a)for(auto y:b)
    if((x.wt-y.wt+6)%6==t)ret.push_back({x.bits,y.bits});
  return ret;
}
Mat pairs(const Mat& z,int u,int v){
  Mat M;
  for(int a=0;a<r;a++)for(int b=a;b<r;b++){
    V row(p);
    for(int j=0;j<p;j++){
      int i=(u+j)%p,k=(v+j)%p;
      row[j]=(z[a][i]*z[b][k]+(a==b?0:z[b][i]*z[a][k]))%q;
    }
    M.push_back(row);
  }
  return M;
}
array<Mat,6> base;
void equations(){
  for(int b=0;b<p;b++){
    if(b&&power(b,p-2,p)<b)continue;
    Mat f=pairs(X,0,1+b),g=pairs(Y,1,b);
    Mat u,v;
    if(!b){u=pairs(X,0,0);v=pairs(Y,0,0);}
    for(auto &L:base)L.emplace_back();
    int i=0;
    for(int a=0;a<r;a++)for(int c=a;c<r;c++,i++){
      int k=0;
      for(int d=0;d<r;d++)for(int e=d;e<r;e++,k++){
        long long x=0;
        for(int j=0;j<p;j++)x+=f[i][j]*g[k][j];
        if(!b){
          x*=2;
          for(int j=0;j<p;j++)x-=u[i][j]*v[k][j];
        }
        base[(a+c-d-e+12)%6].back().push_back((x%q+q)%q);
      }
    }
  }
}
int main(int argc,char**argv){
  if(argc!=7)throw logic_error("P d split A B t-or-minus1");
  init(atoi(argv[1]),atoi(argv[2]),atoi(argv[3]));
  int A=atoi(argv[4]),B=atoi(argv[5]),t=atoi(argv[6]);
  if(A<2||B<2||A>6||B>6)throw logic_error("degree");
  equations();
  for(int w=0;w<6;w++)if(w==t||t<0){
    auto dst=monomials(A,B,w);
    map<pair<int,int>,int> index;
    for(int i=0;i<int(dst.size());i++)index[dst[i]]=i;
    Mat M;
    for(int u=0;u<6;u++){
      auto col=monomials(2,2,u);
      auto factor=monomials(A-2,B-2,(w+6-u)%6);
      for(auto [x,y]:factor){
        vector<int> J;
        for(auto [a,b]:col)J.push_back(index.at({a+x,b+y}));
        for(auto &z:base[u]){
          V row(dst.size());
          for(int i=0;i<int(J.size());i++)row[J[i]]=z.at(i);
          M.push_back(move(row));
        }
      }
    }
    int rank=rk(M,dst.size());
    cout<<p<<" "<<atoi(argv[2])<<" "<<q<<" "<<A<<" "<<B<<" "<<w<<" "
        <<M.size()<<" "<<dst.size()<<" "<<rank<<" "<<dst.size()-rank<<endl;
  }
}
