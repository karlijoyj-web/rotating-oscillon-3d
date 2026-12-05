#include <metal_stdlib>
using namespace metal;
// Cartesian BSSN, normal field momentum, integrated Gamma driver and 1+log lapse.
// Store deviations of the conformal metric from flat space and log(lapse).
struct Params {int n; float h, dt, G, baseWeight, stageWeight, diss, mask;};
constant int slots[3][3]={{0,1,2},{1,3,4},{2,4,5}};
constant float pi4=12.56637061435917f;

inline float3 gradient(device const float* f, int i, thread const int* d, float h) {
    float3 v;
    for(int a=0;a<3;a++){
        int s=d[a]; v[a]=(8.f*(f[i+s]-f[i-s])-(f[i+2*s]-f[i-2*s]))/(12*h);
    }
    return v;
}
inline float3x3 hessian(device const float* f,int i,thread const int* d,float h){
    float3x3 m;
    for(int a=0;a<3;a++){
        int s=d[a]; float mid=f[i];
        m[a][a]=(16*(f[i+s]-mid+f[i-s]-mid)-(f[i+2*s]-mid+f[i-2*s]-mid))/(12*h*h);
        for(int b=0;b<a;b++){
            int t=d[b];
            float c1=(f[i+s+t]-f[i+s-t])-(f[i-s+t]-f[i-s-t]);
            float c2=(f[i+2*(s+t)]-f[i+2*(s-t)])-(f[i-2*(s-t)]-f[i-2*(s+t)]);
            m[a][b]=m[b][a]=(16*c1-c2)/(48*h*h);
        }
    }
    return m;
}
inline float product(float3x3 a,float3x3 b){return dot(a[0],b[0])+dot(a[1],b[1])+dot(a[2],b[2]);}
inline float3x3 inverseSym(float3x3 a){
    float3x3 cof=float3x3(cross(a[1],a[2]),cross(a[2],a[0]),cross(a[0],a[1]));
    return cof*(1.f/dot(a[0],cof[0]));
}
inline float3x3 dyad(float3 a,float3 b){return float3x3(a*b.x,a*b.y,a*b.z);}
inline float3x3 covHess(float3x3 dd,float3 df,thread const float3x3* connection){
    return dd-(connection[0]*df.x+connection[1]*df.y+connection[2]*df.z);
}

kernel void step(device const float* stage [[buffer(0)]],device const float* base [[buffer(1)]],
                 device float* dest [[buffer(2)]],constant Params& p [[buffer(3)]],
                 uint pos [[thread_position_in_grid]]){
    int n=p.n, n3=n*n*n, i=int(pos);
    if(i>=n3)return;
    int ix=i%n,iy=(i/n)%n,iz=i/(n*n);
    float taper=1;
    if(p.mask>0){
        float r=length(float3(ix-n/2,iy-n/2,iz-n/2))*p.h;
        if(r<=p.mask){
            for(int f=0;f<23;f++)dest[f*n3+i]=base[f*n3+i];
            return;
        }
        taper=smoothstep(p.mask,p.mask+1.5f,r);
    }
    int d[3]={1,n,n*n};
    float rhs[23];
    if(min(min(ix,iy),iz)<2 || max(max(ix,iy),iz)>=n-2){
        // Outgoing 1/r condition on each face. Upwind one-sided radial advection.
        float3 r=p.h*(float3(ix,iy,iz)-float(n/2));
        float len=length(r);float3 u=r/len;
        for(int f=0;f<23;f++){
            device const float* val=stage+f*n3;
            float adv=0;
            for(int a=0;a<3;a++){
                int s=(r[a]>0?1:-1)*d[a];
                if(abs(r[a])>=p.h)
                    adv+=abs(u[a])*(3*val[i]-4*val[i-s]+val[i-2*s])/(2*p.h);
            }
            rhs[f]=-(adv+val[i]/len);
        }
    }else{
        float3x3 g, A, dg[3], gammaLo[3], gammaUp[3], lapG;
        float3 grad[6];
        for(int a=0;a<3;a++)for(int b=a;b<3;b++){
            int s=slots[a][b];g[a][b]=g[b][a]=stage[s*n3+i]+float(a==b);
            A[a][b]=A[b][a]=stage[(6+s)*n3+i];
            grad[s]=gradient(stage+s*n3,i,d,p.h);
            for(int k=0;k<3;k++)dg[k][a][b]=dg[k][b][a]=grad[s][k];
        }
        float3x3 gi=inverseSym(g);
        for(int a=0;a<3;a++)for(int b=a;b<3;b++)
            lapG[a][b]=lapG[b][a]=product(gi,hessian(stage+slots[a][b]*n3,i,d,p.h));
        for(int k=0;k<3;k++)for(int a=0;a<3;a++)for(int b=0;b<3;b++)
            gammaLo[k][a][b]=.5f*(dg[a][k][b]+dg[b][k][a]-dg[k][a][b]);
        for(int k=0;k<3;k++)
            gammaUp[k]=gi[k][0]*gammaLo[0]+gi[k][1]*gammaLo[1]+gi[k][2]*gammaLo[2];
        float3 F=float3(stage[14*n3+i],stage[15*n3+i],stage[16*n3+i]);
        float3 dF[3];
        for(int k=0;k<3;k++)dF[k]=gradient(stage+(14+k)*n3,i,d,p.h);
        float3x3 Ric;
        for(int a=0;a<3;a++)for(int b=a;b<3;b++){
            float R=-.5f*lapG[a][b];
            for(int k=0;k<3;k++){
                R+=.5f*(g[k][a]*dF[k][b]+g[k][b]*dF[k][a]+F[k]*(gammaLo[a][b][k]+gammaLo[b][a][k]));
                for(int l=0;l<3;l++)for(int m=0;m<3;m++)
                    R+=gi[l][m]*(gammaUp[k][l][a]*gammaLo[b][k][m]+gammaUp[k][l][b]*gammaLo[a][k][m]+gammaUp[k][a][m]*gammaLo[k][l][b]);
            }
            Ric[a][b]=Ric[b][a]=R;
        }
        float w=stage[12*n3+i],K=stage[13*n3+i];
#if DIRECT_LAPSE
        float alpha=1.f+stage[17*n3+i];
#else
        float alpha=exp(stage[17*n3+i]);
#endif
        float phi=stage[18*n3+i],mom=stage[19*n3+i],invConf=exp(-4*w);
        float3 dw=gradient(stage+12*n3,i,d,p.h), dK=gradient(stage+13*n3,i,d,p.h);
        float3 dlapse=gradient(stage+17*n3,i,d,p.h),dp=gradient(stage+18*n3,i,d,p.h);
        float3x3 ddlapse=hessian(stage+17*n3,i,d,p.h);
#if DIRECT_LAPSE
        float3 da=dlapse;
#else
        float3 da=alpha*dlapse;
        ddlapse=alpha*(ddlapse+dyad(dlapse,dlapse));
#endif
        float3 uw=gi*dw, ua=gi*da;
        float3x3 Hw=covHess(hessian(stage+12*n3,i,d,p.h),dw,gammaUp);
        Ric+=-2.f*Hw+4.f*dyad(dw,dw)-g*(2*product(gi,Hw)+4*dot(dw,uw));
        // Physical scalar Hessian from the conformal connection.
        float3x3 Ha=covHess(ddlapse,da,gammaUp)
                    -2.f*(dyad(dw,da)+dyad(da,dw)-g*dot(da,uw));
        float3x3 Hp=covHess(hessian(stage+18*n3,i,d,p.h),dp,gammaUp);
        float lapPhi=invConf*(product(gi,Hp)+2*dot(dp,uw));
        float3x3 Aup=gi*A*gi;
        float3x3 source=(-1.f)*Ha+alpha*(Ric-2*pi4*p.G*dyad(dp,dp));
        float3x3 dA=invConf*(source-g*(product(gi,source)/3))+alpha*(K*A-2.f*A*gi*A);
        for(int a=0;a<3;a++)for(int b=a;b<3;b++){
            rhs[slots[a][b]]=-2*alpha*A[a][b];rhs[6+slots[a][b]]=dA[a][b];
        }
        rhs[12]=-alpha*K/6;
        float V=phi*phi/(sqrt(1+phi*phi)+1);
        rhs[13]=-invConf*product(gi,Ha)+alpha*(product(A,Aup)+K*K/3+2*pi4*p.G*(mom*mom-V));
        float3 dGamma=-2*(Aup*da)+2*alpha*(6.f*Aup*dw-(2.f/3)*(gi*dK)+2*pi4*p.G*mom*(gi*dp));
        for(int k=0;k<3;k++)rhs[14+k]=dGamma[k]+2*alpha*product(gammaUp[k],Aup);
#if GEODESIC_LAPSE
        rhs[17]=0;
#elif DIRECT_LAPSE
        rhs[17]=-2*alpha*K;
#else
        rhs[17]=-2*K;
#endif
        rhs[18]=alpha*mom;
        rhs[19]=alpha*(lapPhi+K*mom-phi*rsqrt(1+phi*phi))+invConf*dot(ua,dp);
        float3 beta=float3(stage[20*n3+i],stage[21*n3+i],stage[22*n3+i]);
        float3 db[3];float3x3 ddb[3];
        for(int k=0;k<3;k++){
            db[k]=gradient(stage+(20+k)*n3,i,d,p.h);
            ddb[k]=hessian(stage+(20+k)*n3,i,d,p.h);
            rhs[20+k]=.75f*F[k]-.65f*beta[k];
        }
        float divB=db[0][0]+db[1][1]+db[2][2];
        float3 gradDiv=ddb[0][0]+ddb[1][1]+ddb[2][2];
        rhs[12]+=divB/6;
        for(int a=0;a<3;a++)for(int b=a;b<3;b++){
            int s=slots[a][b];
            for(int k=0;k<3;k++){
                rhs[s]+=g[k][a]*db[k][b]+g[k][b]*db[k][a];
                rhs[6+s]+=A[k][a]*db[k][b]+A[k][b]*db[k][a];
            }
            rhs[s]-=(2.f/3)*divB*g[a][b];rhs[6+s]-=(2.f/3)*divB*A[a][b];
        }
        for(int k=0;k<3;k++){
            rhs[14+k]+=-dot(F,db[k])+(2.f/3)*F[k]*divB+dot(gi[k],gradDiv)/3+product(gi,ddb[k]);
        }
        for(int f=0;f<20;f++)rhs[f]+=dot(beta,gradient(stage+f*n3,i,d,p.h));
        for(int f=0;f<23;f++){
            device const float* v=stage+f*n3;
            float ko=0;
            for(int a=0;a<3;a++){
                int s=d[a];ko+=(v[i+2*s]+v[i-2*s]-2*v[i])-4*(v[i+s]+v[i-s]-2*v[i]);
            }
            rhs[f]-=(p.diss/(16*p.h))*ko;
        }
    }
    float u[23];
    for(int f=0;f<23;f++)u[f]=p.baseWeight*base[f*n3+i]+p.stageWeight*(stage[f*n3+i]+p.dt*taper*rhs[f]);
    float3x3 newG,newA;
    for(int a=0;a<3;a++)for(int b=a;b<3;b++){
        newG[a][b]=newG[b][a]=u[slots[a][b]]+float(a==b);newA[a][b]=newA[b][a]=u[6+slots[a][b]];
    }
    float det=determinant(newG);
    float renorm=pow(det,-1.f/3);
    float trace=product(inverseSym(newG),newA);
    newA-=newG*(trace/3);
    // Apply det normalization as a perturbative correction to retain fp32 small fields.
    for(int a=0;a<3;a++)for(int b=a;b<3;b++){
        int s=slots[a][b];u[s]+=(renorm-1)*newG[a][b];u[6+s]=newA[a][b];
    }
    for(int f=0;f<23;f++)dest[f*n3+i]=u[f];
}

// 2:1 static mesh refinement. All child centers lie at a parent grid point.
struct Transfer {int nc,nf,cx,cy,cz;float timeFraction;};
kernel void prolong(device const float* oldCoarse [[buffer(0)]],
 device const float* newCoarse [[buffer(1)]],device float* fine [[buffer(2)]],
 constant Transfer& t [[buffer(3)]],uint pos [[thread_position_in_grid]]){
    int n=t.nf,c=t.nc,n3=n*n*n,c3=c*c*c,i=int(pos);
    if(i>=n3)return;
    int3 q=int3(i%n,(i/n)%n,i/(n*n));
    int edge=min(min(min(q.x,n-1-q.x),min(q.y,n-1-q.y)),min(q.z,n-1-q.z));
    if(edge>=3)return;
    float3 parent=float3(t.cx,t.cy,t.cz)+.5f*(float3(q)-float(n/2));
    int3 j=int3(floor(parent));float3 u=parent-float3(j);
    // Cubic centered interpolation; half-integer nodes have weights -1,9,9,-1 /16.
    for(int f=0;f<23;f++){
        float value=0;
        for(int z=-1;z<=2;z++){
            float wz=u.z==0?float(z==0):((z==0||z==1)?.5625f:-.0625f);
            if(wz==0)continue;
            for(int y=-1;y<=2;y++){
                float wy=u.y==0?float(y==0):((y==0||y==1)?.5625f:-.0625f);
                if(wy==0)continue;
                for(int x=-1;x<=2;x++){
                    float wx=u.x==0?float(x==0):((x==0||x==1)?.5625f:-.0625f);
                    if(wx==0)continue;
                    int a=f*c3+(j.z+z)*c*c+(j.y+y)*c+(j.x+x);
                    value+=wx*wy*wz*mix(oldCoarse[a],newCoarse[a],t.timeFraction);
                }
            }
        }
        fine[f*n3+i]=value;
    }
}
kernel void restrictGrid(device const float* fine [[buffer(0)]], device float* parent [[buffer(1)]],
 constant Transfer& t [[buffer(2)]],uint pos [[thread_position_in_grid]]){
    int n=t.nf,c=t.nc,c3=c*c*c,i=int(pos);
    if(i>=c3)return;
    int3 q=2*(int3(i%c,(i/c)%c,i/(c*c))-int3(t.cx,t.cy,t.cz))+n/2;
    int edge=min(min(min(q.x,n-1-q.x),min(q.y,n-1-q.y)),min(q.z,n-1-q.z));
    if(edge<4)return;
    int s=q.x+n*(q.y+n*q.z);float w=min(1.f,float(edge-3)/4.f);
    for(int f=0;f<23;f++)parent[f*c3+i]=mix(parent[f*c3+i],fine[f*n*n*n+s],w);
}
