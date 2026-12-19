// Box cover for a 4-component Hessian in the ideal entropy norm.
// Double arithmetic with margins. See proof.md for the enclosure argument.
#include <cmath>
#include <algorithm>
#include <iostream>
#include <cstdlib>
using namespace std;
struct I {
  double l,h;
  I(double a=0): l(a),h(a) {}
  I(double a,double b): l(a),h(b) {}
};
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a,I b){return {a.l-b.h,a.h-b.l};}
I operator-(I a){return {-a.h,-a.l};}
I operator*(I a,I b){
  double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
  return {min(min(p,q),min(r,s)),max(max(p,q),max(r,s))};
}
I inv(I a){if(a.l<=0) abort();return {1/a.h,1/a.l};}
I log(I a){return {log(a.l),log(a.h)};}
I square(I a){double u=a.l*a.l,v=a.h*a.h; return {a.l<=0&&a.h>=0?0:min(u,v),max(u,v)};}
double mid(I a){return .5*(a.l+a.h);}
I one(double v){return I(v-1e-10,v+1e-10);}
I w[4],a,b,ratio,h[4],coeff[4],motif,cost,v[4][3];
using Hess=I[4][4];
void add(Hess& H,int i,int j,I z){
  H[i][j]=H[i][j]+z;
  if(i!=j) H[j][i]=H[i][j];
}
I lin(I r,I a,I b){I u=I(r.l)*a+(1-r.l)*b,z=I(r.h)*a+(1-r.h)*b;return {min(u.l,z.l),max(u.h,z.h)};}
// Exact (xL+xC)^2 q(r) extension. r=xL/(xL+xC).
void heavy(Hess& H,I r,I f){
  I q=r*(h[0]+r*(h[1]+r*(h[2]+r*h[3])))*f;
  I qp=(h[0]+r*(2*h[1]+r*(3*h[2]+4*r*h[3])))*f;
  I qpp=(2*h[1]+r*(6*h[2]+12*r*h[3]))*f;
  I d=lin(r,a,b);
  for(int j=0;j<2;j++){
    I k=j==0?ratio:inv(ratio);
    I u=lin(r,a,b*k),z=(j==0?2.:-1.)*inv(a+b);
    I l=log(u*inv(d));
    q=q+z*(d*l-b*(1-r)*log(k));
    qp=qp+z*((a-b)*(l-1)+d*(a-k*b)*inv(u)+b*log(k));
    qpp=qpp-z*square(a*b*(1-k))*inv(d*square(u));
  }
  add(H,0,0,2*q+2*(1-r)*qp+square(1-r)*qpp);
  add(H,0,3,2*q+(1-2*r)*qp-r*(1-r)*qpp);
  add(H,3,3,2*q-2*r*qp+square(r)*qpp);
}
void damp(Hess& H,I x[],int i,int j,int k,I c){
  I y=x[k], z=1-y, f=y*square(square(z)), df=square(z)*z*(1-5*y);
  I ddf=4*square(z)*(5*y-2);
  add(H,i,j,c*f);
  add(H,i,k,c*x[j]*df);
  add(H,j,k,c*x[i]*df);
  add(H,k,k,c*x[i]*x[j]*ddf);
}
bool positive(Hess& H,I x[]){
  // Use the same lower ideal diagonal at all points. Every sign pattern of
  // a tangent vector has one worst matrix; project each onto sum(u)=0.
  double diag[4];
  for(int i=0;i<4;i++) diag[i]=H[i][i].l+.5499/(x[i].h+1e-12)-1e-7;
  for(int m=0;m<8;m++){
    double B[4][4]={};
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)
      B[i][j]=(((m>>i)^(m>>j))&1)?H[i][j].h+1e-7:H[i][j].l-1e-7;
    double M[3][3];
    for(int i=0;i<3;i++)for(int j=i;j<3;j++)
      M[i][j]=(i==j?diag[i]:B[i][j])-B[i][3]-B[j][3]+diag[3];
    if(M[0][0]<=1e-6)return false;
    double d0=1/M[0][0];
    double d1=M[1][1]-M[0][1]*M[0][1]*d0;
    if(d1<=1e-6)return false;
    double y=M[1][2]-M[0][1]*M[0][2]*d0;
    if(M[2][2]-M[0][2]*M[0][2]*d0-y*y/d1<=1e-6)return false;
  }
  return true;
}
bool assess(I r,I s,I k,int m,bool print=false){
  I x[]={s*r,(1-s)*(1-k),(1-s)*k,s*(1-r)};
  I temp=v[m][0],lk=v[m][1],lc=v[m][2];
  Hess H={};
  heavy(H,r,lc);
  I D=lin(s,lin(r,w[0],w[3]),lin(k,w[2],w[1]));
  I amp=2*(w[0]+w[2])*inv(D)*lk;
  I l=x[0]*inv(D),p=x[2]*inv(D);
  for(int i=0;i<4;i++)for(int j=i;j<4;j++){
    I left=(i==0?1.:0.)-l*w[i],right=(j==2?1.:0.)-p*w[j];
    I u=(j==0?1.:0.)-l*w[j],z=(i==2?1.:0.)-p*w[i];
    add(H,i,j,amp*(left*right+u*z));
  }
  add(H,0,1,cost-7381*temp+motif*square(x[2])*x[2]);
  add(H,0,2,3*motif*x[1]*square(x[2]));
  add(H,1,2,cost+3*motif*x[0]*square(x[2]));
  add(H,2,2,6*motif*x[0]*x[1]*x[2]);
  add(H,1,3,2171*temp);
  add(H,2,3,2171*temp);
  damp(H,x,0,1,2,-temp*coeff[0]);
  damp(H,x,0,1,3,-temp*coeff[1]);
  damp(H,x,0,2,3,-temp*coeff[2]);
  damp(H,x,1,2,3,-temp*coeff[3]);
  if(print){
    for(auto& row:H) for(auto& entry:row) cout<<mid(entry)<<" ";
    cout<<endl;
    return true;
  }
  return positive(H,x);
}
long long cells=0;
int deepest=0;
void cover(I r,I s,I k,int m,int depth=0){
  if(assess(r,s,k,m)){cells++;deepest=max(deepest,depth);return;}
  if(depth>65){cerr<<m<<" failure "<<mid(r)<<" "<<mid(s)<<" "<<mid(k)<<endl;exit(2);}
  double dr=(r.h-r.l)*(1.2+1.5*s.h);
  double ds=(s.h-s.l)*2.5;
  double dk=(k.h-k.l)*(1-s.l)*2;
  if(dr>=max(ds,dk)){
    cover({r.l,mid(r)},s,k,m,depth+1);cover({mid(r),r.h},s,k,m,depth+1);
  }else if(ds>=dk){
    cover(r,{s.l,mid(s)},k,m,depth+1);cover(r,{mid(s),s.h},k,m,depth+1);
  }else{
    cover(r,s,{k.l,mid(k)},m,depth+1);cover(r,s,{mid(k),k.h},m,depth+1);
  }
}
I read(){double t;if(!(cin>>t))abort(); return one(t);}
int main(int argc, char**){
  for(auto& x:w)x=read();
  a=read();b=read();ratio=read();
  for(auto& x:h)x=read();
  for(auto& x:coeff)x=read();
  motif=read();cost=read();
  for(auto& u:v)for(auto& x:u)x=read();
  if(argc>1){
    double r,s,k;
    cout.precision(16);
    while(cin>>r>>s>>k) for(int m=0;m<4;m++) assess(r,s,k,m,true);
    return 0;
  }
  for(int m=0;m<4;m++){
    deepest=0;cells=0;
    cover({0,1},{0,1},{0,1},m);
    cout<<cells<<" "<<deepest<<endl;
  }
}
