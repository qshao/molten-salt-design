// Composition enclosure on five-component simplexes, in reduced units RT.
// Reads pure input matrices computed at both ends of a reciprocal T interval.
// Uses double precision, explicit positive margins, no directed rounding.
#include <array>
#include <algorithm>
#include <string>
#include <iostream>
#include <iomanip>
#include <cmath>
// Study 40 extends curvature36.cpp (original code included below) to
// constant, linear, and two-sign repeat states in the Study 38 tree.
using namespace std;
constexpr int N=5;
using Vec=array<double,N>;
using Mat=array<Vec,N>;
struct Box { Vec lo,hi; };
struct Bound {double l,h;};
Bound operator+(Bound a,Bound b){return {a.l+b.l,a.h+b.h};}
Bound operator*(Bound a,Bound b){
    double u=a.l*b.l,v=a.h*b.l,w=a.l*b.h,z=a.h*b.h;
    return {min(min(u,v),min(w,z)),max(max(u,v),max(w,z))};
}
Bound operator*(double x,Bound a){return x<0?Bound{x*a.h,x*a.l}:Bound{x*a.l,x*a.h};}
struct Term {array<int,3> pos;int mode;double c;array<double,3>w;};
struct System {
    int count=0;
    array<Term,10> terms;
    Mat lower,upper,C,J;
    Vec k,d;
    double eta,b0,b1,n,m,rel;
    array<Mat,N> W{};
    long long calls=0, cap;
    int depth=0;
    Box stop{};
    bool check(Box box,int level);
    bool stable(const Box& box);
};

bool System::stable(const Box& box){
    const Vec &x=box.lo,&y=box.hi;
    Vec pl{},ph{},sl{},sh{};
    double qq=1e100,rl=1e100,rh=-1e100;
    // Use greedy bounds
    // for k.x and the linear fractional radius by adding remaining mass.
    double sum=0, q0=0, kd=0;
    for(int i=0;i<N;i++){
        sum+=x[i];q0+=x[i]*k[i];kd+=x[i]*k[i]*d[i];
        sl[i]=exp(-n*y[i]); sh[i]=exp(-n*x[i]);
        pl[i]=1-sh[i];ph[i]=1-sl[i];
    }
    // k in descending order, d in ascending order. Fractional extrema
    // require k_i (d_i-r) ordered. This is checked in the input writer.
    double left=1-sum,right=1-sum,kl=q0,kh=q0,dl=kd,dh=kd;
    for(int i=0;i<N;i++){
        int j=N-1-i;
        double a=min(left,y[i]-x[i]),b=min(right,y[j]-x[j]);
        kl+=a*k[i];dl+=a*k[i]*d[i];kh+=b*k[j];dh+=b*k[j]*d[j];
        left-=a;right-=b;
    }
    qq=kh;rl=dl/kl;rh=dh/kh;
    Mat L=lower,H=upper;Vec a{},b{};
    double z0=1,z1=1;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)for(int l=j+1;l<N;l++){
        double h=W[i][j][l];
        z0+=h*pl[i]*pl[j]*pl[l];
        z1+=h*ph[i]*ph[j]*ph[l];
        a[i]+=h*pl[j]*pl[l];a[j]+=h*pl[i]*pl[l];a[l]+=h*pl[i]*pl[j];
        b[i]+=h*ph[j]*ph[l];b[j]+=h*ph[i]*ph[l];b[l]+=h*ph[i]*ph[j];
    }
    for(int i=0;i<N;i++){
        double li=n*sl[i]*a[i]/(z1-ph[i]*(b[i]-a[i]));
        L[i][i]+=(1-rel)/max(1.e-18,y[i])+li*(li+n)/m;
        for(int j=0;j<N;j++)if(i!=j) L[i][i]+=2*b0*C[i][j]*x[j];
        for(int j=0;j<N;j++)L[i][i]+=2*J[i][j]*(J[i][j]<0?y[j]:x[j]);
        for(int j=i+1;j<N;j++){
            double v=0,u=0;
            for(int l=0;l<N;l++){u+=W[i][j][l]*pl[l];v+=W[i][j][l]*ph[l];}
            double lo=(a[i]-pl[j]*u)*(a[j]-pl[i]*u)-v*(z1-ph[i]*b[i]-ph[j]*b[j]+ph[i]*ph[j]*v);
            double hi=(b[i]-ph[j]*v)*(b[j]-ph[i]*v)-u*(z0-pl[i]*a[i]-pl[j]*a[j]+pl[i]*pl[j]*u);
            double low=n*n*sl[i]*sl[j]/(m*z1*z1),up=n*n*sh[i]*sh[j]/(m*z0*z0);
            L[i][j]+=2*b0*(x[i]*C[i][j]+x[j]*C[j][i])+lo*(lo<0?up:low);
            H[i][j]+=2*b1*(y[i]*C[i][j]+y[j]*C[j][i])+hi*(hi<0?low:up);
            L[i][j]+=2*(min(x[i]*J[i][j],y[i]*J[i][j])+min(x[j]*J[j][i],y[j]*J[j][i]));
            H[i][j]+=2*(max(x[i]*J[i][j],y[i]*J[i][j])+max(x[j]*J[j][i],y[j]*J[j][i]));
        }
    }
    // For a triple, p=6 x_i x_j x_k, term p*U(w.x). Bound the three
    // distinct product-rule pieces of the Hessian independently on the box.
    for(int h=0;h<count;h++){
        auto& q=terms[h];
        Bound X[3],g[3],z{q.c,q.c};
        for(int j=0;j<3;j++){
            X[j]={x[q.pos[j]],y[q.pos[j]]};
            z=z+q.w[j]*X[j];
        }
        Bound p=6.0*X[0]*X[1]*X[2];
        for(int j=0;j<3;j++)g[j]=6.0*X[(j+1)%3]*X[(j+2)%3];
        Bound U=z,D{1,1},DD{0,0};
        if(q.mode==1){
            double large=max(abs(z.l),abs(z.h)),small=z.l*z.h<=0?0:min(abs(z.l),abs(z.h));
            U={-log(cosh(large)),-log(cosh(small))};
            D={-tanh(z.h),-tanh(z.l)};
            DD={-1.0/(cosh(small)*cosh(small)),-1.0/(cosh(large)*cosh(large))};
        }
        for(int j=0;j<3;j++)for(int k=j;k<3;k++){
            Bound a=(q.w[k]*g[j]+q.w[j]*g[k])*D+(q.w[j]*q.w[k])*p*DD;
            if(j!=k)a=a+6.0*X[3-j-k]*U;
            L[q.pos[j]][q.pos[k]]+=a.l;
            H[q.pos[j]][q.pos[k]]+=a.h;
        }
    }
    // Multiplication by a trial direction of specified signs selects a lower
    // quadratic form for every independent entry. Positive-definiteness on the
    // entire tangent space suffices for each choice, with no sign constraints.
    for(double r:{rl,rh}){
        Vec f{};for(int i=0;i<N;i++)f[i]=k[i]*(d[i]-r)*sqrt(eta*b1/qq);
        for(int bits=1;bits<16;bits++){
            Mat B{};
            for(int i=0;i<N;i++)for(int j=i;j<N;j++)
                B[i][j]=B[j][i]=((((bits>>i)^(bits>>j))&1)?H[i][j]:L[i][j])-f[i]*f[j];
            for(int i=0;i<4;i++){
                for(int j=i;j<4;j++){
                    double u=B[i][j]-B[i][4]-B[4][j]+B[4][4];
                    for(int l=0;l<i;l++)u-=B[l][i]*B[l][j];
                    if(i==j){
                        if(!(u>1.e-6))return false;
                        B[i][i]=sqrt(u);
                    }else B[i][j]=u/B[i][i];
                }
            }
        }
    }
    return true;
}
bool System::check(Box box,int level){
    if(++calls>cap || level>105){stop=box;return false;}
    depth=max(depth,level);
    double a=0,b=0;
    for(int i=0;i<N;i++){a+=box.lo[i];b+=box.hi[i];}
    if(a>1.+1.e-13||b<1.-1.e-13)return true;
    for(int i=0;i<N;i++){
        double original=box.lo[i];
        box.lo[i]=max(box.lo[i],1-b+box.hi[i]-1.e-13);
        box.hi[i]=min(box.hi[i],1-a+original+1.e-13);
    }
    if(stable(box))return true;
    double best=0,mid=0;int axis=0;
    for(int i=0;i<N;i++){
        double x=box.lo[i],y=box.hi[i];
        double width=log((y+.013)/(x+.013))+2*(y-x);
        if(width>best){
            axis=i; best=width;
            mid=0.75*sqrt((x+.013)*(y+.013))-0.75*.013+0.125*(x+y);
        }
    }
    Box p=box;
    p.hi[axis]=mid;
    box.lo[axis]=mid;
    return check(p,level+1)&&check(box,level+1);
}
int main(){
    System s;
    cin>>s.cap>>s.eta>>s.b0>>s.b1>>s.n>>s.m>>s.rel;
    for(auto& x:s.k)cin>>x;
    for(auto& x:s.d)cin>>x;
    for(auto& M:{&s.lower,&s.upper,&s.C,&s.J})for(auto& v:*M)for(auto& x:v)cin>>x;
    for(auto& M:s.W)for(auto& v:M)for(auto& x:v)cin>>x;
    cin>>s.count;
    if(s.count>10||s.count<0)return 3;
    for(int i=0;i<s.count;i++){
        auto& q=s.terms[i];
        for(int& j:q.pos)cin>>j;
        cin>>q.mode>>q.c;
        for(double& a:q.w)cin>>a;
    }
    if(!cin)return 1;
    string extra; if(cin>>extra)return 2;
    Box box{};box.hi.fill(1);
    bool ok=s.check(box,0);
    cout<<setprecision(14)<<ok<<" "<<s.calls<<" "<<s.depth;
    if(!ok)for(int i=0;i<N;i++)cout<<" "<<s.stop.lo[i]<<" "<<s.stop.hi[i];
    cout<<"\n";
}
