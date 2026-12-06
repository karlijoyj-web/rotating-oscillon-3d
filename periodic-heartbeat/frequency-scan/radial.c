/* Node-centered radial Klein-Gordon field and two real l=2 quadratures.
   Python supplies synchronized initial fields and velocities. The damped
   centered-time stencil evolves all three on the same radiating background. */
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

static double second(const double *u, int i, int n, double inv12h2) {
    double left = i == 1 ? -u[1] : u[i-2];
    double right = i == n-2 ? -u[n-2] : u[i+2];
    return (-left + 16*u[i-1] - 30*u[i] + 16*u[i+1] - right)*inv12h2;
}

int radial(int model, int n, double h, double dt, int steps, int stride,
           double sponge, const double *initial, const double *velocity, double *out) {
    size_t block = (size_t)3*n;
    double *storage = calloc(3*block + 3*(size_t)n, sizeof(double));
    if (!storage) return 1;
    double *old=storage, *now=old+block, *next=now+block;
    double *keep=next+block, *fac=keep+n, *barrier=fac+n;
    memcpy(now, initial, block*sizeof(double));
    const double inv12h2=1/(12*h*h);
    for (int i=1; i<n-1; ++i) {
        double r=i*h, x=fmax(0.,(r-sponge)/((n-1)*h-sponge));
        double gamma=2*x*x*x;
        keep[i]=(1-gamma*dt/2)/(1+gamma*dt/2);
        fac[i]=dt*dt/(1+gamma*dt/2);
        barrier[i]=6/(r*r);
    }
    for (int step=0; step<=steps; ++step) {
        for (int i=1; i<n-1; ++i) {
            double r=i*h, field=now[i]/r, f2=field*field;
            double force, curvature;
            if (model==0) {
                double g=cbrt(1+f2);
                force=field/(g*g);
                curvature=(1-f2/3)/(g*g*(1+f2));
            } else {
                force=field*(1-f2+.25*f2*f2);
                curvature=1-3*f2+1.25*f2*f2;
            }
            for (int k=0; k<3; ++k) {
                size_t j=(size_t)k*n+i;
                double acc=second(now+(size_t)k*n,i,n,inv12h2)
                          -(k==0 ? r*force : (barrier[i]+curvature)*now[j]);
                if (step==0) {
                    double gamma=2*(1-keep[i])/(dt*(1+keep[i]));
                    old[j]=now[j]-dt*velocity[j]+.5*dt*dt*(acc-gamma*velocity[j]);
                }
                next[j]=now[j]+keep[i]*(now[j]-old[j])+fac[i]*acc;
            }
        }
        if (step%stride==0) {
            double *row=out+5*(size_t)(step/stride);
            row[0]=step*dt;
            row[1]=(8*now[1]-now[2])/(6*h);
            for (int i=1; i*h<=22+1e-9 && i<n-1; ++i) {
                double a=now[n+i], b=now[2*n+i];
                double va=(next[n+i]-old[n+i])/(2*dt);
                double vb=(next[2*n+i]-old[2*n+i])/(2*dt);
                double spin=h*(b*va-a*vb);
                if (i*h<=15+1e-9) row[2]+=spin*(fabs(i*h-15)<1e-9 ? .5 : 1);
                row[3]+=spin*(fabs(i*h-22)<1e-9 ? .5 : 1);
                if (i*h<=15+1e-9) row[4]+=h*(a*a+b*b);
            }
        }
        double *swap=old; old=now; now=next; next=swap;
    }
    free(storage);
    return 0;
}
