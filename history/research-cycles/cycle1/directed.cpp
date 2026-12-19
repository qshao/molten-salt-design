// Outward-rounded composition bounds for Study 38 and its explicit ion rule.
// Positive-definiteness of interval endpoints on tangent sign cones.
// All interval endpoints are binary64. Do not compile with fast-math or FMA.
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace std;

static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(uint64_t));
inline double next_up(double x) {
    if(x==0) return numeric_limits<double>::denorm_min();
    uint64_t u;
    memcpy(&u,&x,8);
    u=(x>0)? u+1 : u-1;
    memcpy(&x,&u,8);
    return x;
}
inline double up(double x){return next_up(x);}
inline double down(double x){return -next_up(-x);}
struct I {
    double l,h;
    I():l(0),h(0){}
    I(double value):l(value),h(value){}
    I(double lo,double hi):l(lo),h(hi){}
};
inline I operator+(I a,I b){return {down(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {down(a.l-b.h),up(a.h-b.l)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator*(I a,I b){
    double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
    return {down(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
inline I sq(I x) {
    double p=x.l*x.l,q=x.h*x.h;
    return {(x.l<=0&&x.h>=0)?0:down(min(p,q)),up(max(p,q))};
}
inline I rec(I x){
    if(!(x.l>0))throw runtime_error("denominator");
    return {down(1/x.h),up(1/x.l)};
}
inline I operator/(I a,I b){return a*rec(b);}
inline I unit(I x){return {max(0.,x.l),min(1.,x.h)};}
inline I unite(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
// e^(-q), 0<=q<=12.  At q/128 the alternating series is enclosed by
// the truncations at degree 9 and 10. Use Horner with an interval last term.
inline I attenuation(double q) {
    if(q<0 || q>12.1)throw runtime_error("bad exponential argument");
    I x=I(q)/128;
    I a=1-I(0.,1.)*x/10;
    for(int j=9;j>=1;--j)a=1-a*x/j;
    for(int i=0;i<7;i++)a=sq(a);
    return unit(a);
}
// -log cosh and its two derivatives. z is a difference of fractions.
// Compute cosh via e^-x. log(c)=2 atanh((c-1)/(c+1)), 0<=r<=.22.
// The final tail after power 17 is bounded with a geometric series.
array<I,3> twosign(double z){
    I b=attenuation(abs(z)),b2=sq(b);
    I c=(1+b2)/(2*b);
    I r=unit((c-1)/(c+1)),v=sq(r);
    I tail=I(0,1)*rec(19*(1-v));
    for(int k=17;k>=1;k-=2)tail=rec(k)+v*tail;
    return {-2*r*tail,(z<0?1.:-1.)*(1-b2)/(1+b2),-rec(sq(c))};
}
constexpr int N=5;
using vec=array<I,N>;
using mat=array<vec,N>;
using reals=array<double,N>;
struct Term {array<int,3> id;int mode; I c;array<int,3>w;};
struct Model {
    vec k,d;
    mat thermal,C;
    array<mat,N> W{};
    I eta,beta,rel;
    array<Term,10> term;
    int count;
    long long calls=0,cap=10000000,passed=0,skipped=0;
    int depth=0;
    double min_pivot=1e99;
    vec stop{};
    bool prove(vec X,int level);
    bool test(const vec& X);
    mat hessian(const vec& X);
    I radial(const vec& X,double& qmin);
};
// Bound q and the weighted mean radius by the two extreme orderings.
// For all r between d_min and d_max, k_i(d_i-r) increases with i. Thus a
// transfer to a larger i increases the mean. k decreases with i.
I Model::radial(const vec& X,double& qmin){
    I result;
    qmin=1e99;
    for(int flag:{0,1}){
        I left=1,q=0,z=0;
        for(int j=0;j<N;j++)left=left-X[j].l;
        for(int j=0;j<N;j++){
            int i=flag? N-1-j:j;
            I room=I(X[i].h)-X[i].l;
            I take(max(0.,min(left.l,room.l)),max(0.,min(left.h,room.h)));
            I y=I(X[i].l)+take;
            left=left-take;
            q=q+k[i]*y; z=z+k[i]*d[i]*y;
        }
        qmin=min(qmin,q.l);
        result=flag?unite(result,z/q):z/q;
    }
    return result;
}
// Full Hessian in units RT except the coherent radial term.
mat Model::hessian(const vec& X){
    mat H=thermal;
    vec E{},P{},A{};
    I Z=1;
    for(int i=0;i<N;i++){
        I h=12*X[i];
        E[i]=unite(attenuation(max(0.,h.l)),attenuation(h.h));
        P[i]=unit(1-E[i]);
    }
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)for(int l=j+1;l<N;l++){
        I w=W[i][j][l];
        Z=Z+w*P[i]*P[j]*P[l];
        A[i]=A[i]+w*P[j]*P[l];
        A[j]=A[j]+w*P[i]*P[l];
        A[l]=A[l]+w*P[i]*P[j];
    }
    I inv=rec(Z),inv2=sq(inv);
    for(int i=0;i<N;i++){
        I part=12*E[i]*A[i]*inv;
        I term2=part*(part+12)/6;
        // Lower bound on ideal diagonal, also for limiting faces.
        H[i][i]=H[i][i]+(1-rel)/max(1.e-13,X[i].h)+term2;
        for(int j=0;j<N;j++)if(j!=i)H[i][i]=H[i][i]+2*beta*C[i][j]*X[j];
        for(int j=i+1;j<N;j++){
            // Z = A + B p_i + C p_j + D p_i p_j. The numerator of the
            // off-diagonal Hessian reduces to B*C-A*D. Only three other
            // species can occur in A, B, C and D.
            I a=1,b=0,c=0,dij=0;
            int u[3],n=0;
            for(int k=0;k<N;k++)if(k!=i&&k!=j)u[n++]=k;
            a=a+W[u[0]][u[1]][u[2]]*P[u[0]]*P[u[1]]*P[u[2]];
            for(int m=0;m<3;m++){
                int p=u[m],q=u[(m+1)%3];
                dij=dij+W[i][j][p]*P[p];
                b=b+W[i][p][q]*P[p]*P[q];
                c=c+W[j][p][q]*P[p]*P[q];
            }
            H[i][j]=H[i][j]+2*beta*(X[i]*C[i][j]+X[j]*C[j][i])
                +24*E[i]*E[j]*(b*c-a*dij)*inv2;
        }
    }
    for(int m=0;m<count;m++){
        const auto& t=term[m];
        I x[3],g[3],z=t.c;
        for(int j=0;j<3;j++){
            x[j]=X[t.id[j]];
            z=z+t.w[j]*x[j];
        }
        I p=6*x[0]*x[1]*x[2];
        for(int j=0;j<3;j++)g[j]=6*x[(j+1)%3]*x[(j+2)%3];
        I U=z,D=1,DD=0;
        if(t.mode){
            auto q=twosign(z.l),r=twosign(z.h);
            U=unite(q[0],r[0]); D=unite(q[1],r[1]); DD=unite(q[2],r[2]);
            if(z.l<=0&&z.h>=0){U=unite(U,0);DD=unite(DD,-1);}
        }
        for(int j=0;j<3;j++)for(int k=j;k<3;k++){
            I v=(t.w[k]*g[j]+t.w[j]*g[k])*D+t.w[j]*t.w[k]*p*DD;
            if(j!=k)v=v+6*x[3-j-k]*U;
            auto& h=H[t.id[j]][t.id[k]];
            h=h+v;
        }
    }
    return H;
}
bool Model::test(const vec& X){
    mat H=hessian(X);
    double qmin;
    I r=radial(X,qmin);
    I b=eta*beta.h/qmin;
    // All choices of signs of a zero-sum direction modulo global reversal.
    // The negative square is bounded at each endpoint of the radial interval.
    for(double z:{r.l,r.h}){
        mat f{};
        vec v{};
        for(int i=0;i<N;i++)v[i]=k[i]*(d[i]-z);
        for(int i=0;i<N;i++)for(int j=i;j<N;j++){
            I u=b*v[i]*v[j];
            f[i][j]=I(H[i][j].l)-u;
            if(i!=j)f[j][i]=I(H[i][j].h)-u;
        }
        for(int mask=1;mask<16;mask++){
            I pivot[4],L[4][4];
            // LDL^T on basis e_i-e_4; lower endpoint for equal signs.
            for(int i=0;i<4;i++){
                I a=(mask>>i)&1 ? f[4][i] : f[i][4];
                for(int j=i;j<4;j++){
                    I c=(mask>>j)&1 ? f[4][j] : f[j][4];
                    I u=((((mask>>i)^(mask>>j))&1)?f[j][i]:f[i][j])-a-c+f[4][4];
                    for(int k=0;k<i;k++)u=u-pivot[k]*L[k][i]*L[k][j];
                    if(i==j){
                        if(!(u.l>0.000001 && isfinite(u.h)))return false;
                        pivot[i]=u;
                    }else L[i][j]=u/pivot[i];
                }
            }
        }
    }
    return true;
}
bool Model::prove(vec X,int level){
    if(++calls>cap||level>105){stop=X;return false;}
    depth=max(depth,level);
    I total=0;
    for(I v:X)total=total+v;
    if(total.l>1||total.h<1){++skipped;return true;}
    for(int i=0;i<N;i++){
        I s=1;
        for(int j=0;j<N;j++)if(i!=j)s=s-X[j];
        X[i]={max(s.l,X[i].l),min(s.h,X[i].h)};
        if(X[i].l>X[i].h){++skipped;return true;}
    }
    if(test(X)){++passed;return true;}
    double best=0,mid=0;int axis=0;
    for(int i=0;i<N;i++){
        double x=X[i].l,y=X[i].h;
        double width=log((y+.013)/(x+.013))+2*(y-x);
        if(width>best){
            axis=i;best=width;mid=0.75*sqrt((x+.013)*(y+.013))-0.75*.013+0.125*(x+y);
        }
    }
    if(!(X[axis].l<mid&&mid<X[axis].h)){stop=X;return false;}
    vec P=X;P[axis].h=mid;X[axis].l=mid;
    return prove(P,level+1)&&prove(X,level+1);
}
int main(int argc,char** argv){
    cout<<setprecision(17);
    Model m;
    auto read=[](I& y){cin>>y.l>>y.h;if(!cin||!(y.l<=y.h))throw runtime_error("input");};
    cin>>m.cap;
    for(auto p:{&m.eta,&m.beta,&m.rel})read(*p);
    for(auto p:{&m.k,&m.d})for(auto& v:*p)read(v);
    for(auto p:{&m.thermal,&m.C})for(auto& v:*p)for(auto& z:v)read(z);
    for(auto& A:m.W)for(auto& v:A)for(auto& z:v)read(z);
    cin>>m.count;
    if(m.count<0||m.count>10)return 2;
    for(int j=0;j<m.count;j++){
        auto& t=m.term[j];for(auto& p:t.id)cin>>p;cin>>t.mode;read(t.c);for(auto& p:t.w)cin>>p;
        if(!cin||t.id[0]<0||t.id[2]>4||t.id[0]>=t.id[1]||t.id[1]>=t.id[2])return 3;
    }
    for(int i=1;i<N;i++){
        if(m.k[i-1].l<=m.k[i].h||m.d[i-1].h>=m.d[i].l)return 4;
        for(double r:{m.d[0].l,m.d[4].h}){
            if((m.k[i]*(m.d[i]-r)-m.k[i-1]*(m.d[i-1]-r)).l<=0)return 5;
        }
    }
    vec box;for(auto& v:box)v=I(0,1);
    if(argc>1){
        while(cin>>box[0].l>>box[0].h){
            for(int i=1;i<N;i++)read(box[i]);
            mat H=m.hessian(box);
            double q;
            I r=m.radial(box,q);
            cout<<q<<" "<<r.l<<" "<<r.h;
            for(int i=0;i<N;i++)for(int j=i;j<N;j++)cout<<" "<<H[i][j].l<<" "<<H[i][j].h;
            cout<<"\n";
        }
        return 0;
    }
    bool pass=m.prove(box,0);
    cout<<pass<<" "<<m.calls<<" "<<m.depth<<" "<<m.passed<<" "<<m.skipped;
    if(!pass)for(auto v:m.stop)cout<<" "<<v.l<<" "<<v.h;
    cout<<"\n";
}
