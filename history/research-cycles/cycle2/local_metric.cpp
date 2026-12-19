// Include after directed.cpp (cycle 1 proof kernel), with main renamed.
// Test a liquid curvature lower bound a*ideal + b*dLi^2 on the LR-K face.
I coeffL;
bool use_SP=false;
array<array<I,3>,3> coefficient;
bool Model::test(const vec& X){
    const int idx[3]={0,2,3};
    mat H{};
    if(use_SP){
        for(int i:idx) H[i][i]=(1-rel)/X[i].h;
        int s=0;
        for(int u=0;u<3;u++) for(int v=u+1;v<3;v++){
            int i=idx[u],j=idx[v];
            auto c=coefficient[s++];
            I z=(1+X[i]-X[j])/2;
            I A=c[0]+z*(c[1]+z*c[2]), B=c[1]+2*z*c[2], C=c[2]/2;
            H[i][i]=H[i][i]+X[j]*B+X[i]*X[j]*C;
            H[j][j]=H[j][j]-X[i]*B+X[i]*X[j]*C;
            H[i][j]=A+(X[i]-X[j])*B/2-X[i]*X[j]*C;
        }
    }else{
        H=hessian(X);
        double qmin;
        I r=radial(X,qmin);
        I qmax=0;
        for(int i:idx)qmax=qmax+k[i]*X[i];
        I b=eta*beta/I(qmin,qmax.h);
        for(int i:idx)for(int j:idx)if(i<=j){
            H[i][j]=H[i][j]-b*k[i]*(d[i]-r)*k[j]*(d[j]-r);
        }
    }
    I A=H[0][0]-2*H[0][3]+H[3][3]-coeffL;
    I B=H[0][2]-H[0][3]-H[2][3]+H[3][3];
    I C=H[2][2]-2*H[2][3]+H[3][3];
    return A.l>0 && C.l>0 && (A*C-sq(B)).l>0;
}
