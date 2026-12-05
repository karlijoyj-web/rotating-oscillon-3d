#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static inline double V_pot(double f, int pot){ double s=1+f*f; return pot==0?(sqrt(s)-1):(1.5*(cbrt(s)-1)); }
static inline double Vp(double f, int pot){ double s=1+f*f; if(pot==0) return f/sqrt(s); double c=cbrt(s); return f/(c*c); }
static inline double go(const double *a, int i, int N){ return i<0?-a[-1-i]:(i>=N?0.0:a[i]); }
static void rhs(const double *u,const double *ut,double *du,double *dut,const double *r,const double *g,int N,double dr,int pot){
    double c=1.0/(12*dr*dr);
    for(int i=0;i<N;i++){
        double d2=(-go(u,i-2,N)+16*go(u,i-1,N)-30*u[i]+16*go(u,i+1,N)-go(u,i+2,N))*c;
        du[i]=ut[i]; dut[i]=d2 - r[i]*Vp(u[i]/r[i],pot) - g[i]*ut[i];
    }
}
static void gen(int pot, double A, double R, const char *path){
    double dr=0.05, dt=0.01, Rmax=56.0, Rsp=34.0; int N=(int)llround(Rmax/dr);
    double *r=calloc(N,8),*g=calloc(N,8),*u=calloc(N,8),*ut=calloc(N,8),*k1=calloc(N,8),*kt1=calloc(N,8),*k2=calloc(N,8),*kt2=calloc(N,8),*k3=calloc(N,8),*kt3=calloc(N,8),*k4=calloc(N,8),*kt4=calloc(N,8),*tu=calloc(N,8),*tut=calloc(N,8);
    for(int i=0;i<N;i++){ r[i]=(i+0.5)*dr; if(r[i]>Rsp){double s=(r[i]-Rsp)/(Rmax-Rsp); g[i]=2*s*s*s;} u[i]=r[i]*A*exp(-(r[i]*r[i])/(R*R)); }
    long nrel=(long)llround(2000.0/dt);
    for(long s=0;s<nrel;s++){
        rhs(u,ut,k1,kt1,r,g,N,dr,pot); for(int i=0;i<N;i++){tu[i]=u[i]+0.5*dt*k1[i];tut[i]=ut[i]+0.5*dt*kt1[i];}
        rhs(tu,tut,k2,kt2,r,g,N,dr,pot); for(int i=0;i<N;i++){tu[i]=u[i]+0.5*dt*k2[i];tut[i]=ut[i]+0.5*dt*kt2[i];}
        rhs(tu,tut,k3,kt3,r,g,N,dr,pot); for(int i=0;i<N;i++){tu[i]=u[i]+dt*k3[i];tut[i]=ut[i]+dt*kt3[i];}
        rhs(tu,tut,k4,kt4,r,g,N,dr,pot); for(int i=0;i<N;i++){u[i]+=(dt/6)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]); ut[i]+=(dt/6)*(kt1[i]+2*kt2[i]+2*kt3[i]+kt4[i]);}
    }
    double prev=ut[0], t1=-1, tl=-1; int np=0;
    for(int s=0;s<20000;s++){
        rhs(u,ut,k1,kt1,r,g,N,dr,pot); for(int i=0;i<N;i++){tu[i]=u[i]+0.5*dt*k1[i];tut[i]=ut[i]+0.5*dt*kt1[i];}
        rhs(tu,tut,k2,kt2,r,g,N,dr,pot); for(int i=0;i<N;i++){tu[i]=u[i]+0.5*dt*k2[i];tut[i]=ut[i]+0.5*dt*kt2[i];}
        rhs(tu,tut,k3,kt3,r,g,N,dr,pot); for(int i=0;i<N;i++){tu[i]=u[i]+dt*k3[i];tut[i]=ut[i]+dt*kt3[i];}
        rhs(tu,tut,k4,kt4,r,g,N,dr,pot); for(int i=0;i<N;i++){u[i]+=(dt/6)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]); ut[i]+=(dt/6)*(kt1[i]+2*kt2[i]+2*kt3[i]+kt4[i]);}
        if(prev>0 && ut[0]<=0 && u[0]>0){ if(t1<0) t1=s*dt; tl=s*dt; np++; if(np>=6) break; }
        prev=ut[0];
    }
    double w0=2*M_PI*(np-1)/(tl-t1), E16=0;
    for(int i=0;i<N && r[i]<=16;i++){ double p=u[i]/r[i],pt=ut[i]/r[i],pm=i==0?p:u[i-1]/r[i-1],pp=i+1<N?u[i+1]/r[i+1]:0,dp=(pp-pm)/(2*dr); E16+=(0.5*pt*pt+0.5*dp*dp+V_pot(p,pot))*4*M_PI*r[i]*r[i]*dr; }
    FILE *f=fopen(path,"w"); fprintf(f,"# N=%d dr=%.12g pot=%d w0=%.8f E16=%.4f\n",N,dr,pot,w0,E16);
    for(int i=0;i<N;i++) fprintf(f,"%.15e %.15e %.15e\n",r[i],u[i]/r[i],ut[i]/r[i]);
    fclose(f); printf("Saved %s: pot=%d w0=%.5f E16=%.1f\n", path, pot, w0, E16);
}
int main(void){
    gen(0, 13.0, 6.3, "seed_m12_A130.dat");
    gen(0, 11.0, 6.0, "seed_wA145.dat");
    return 0;
}
