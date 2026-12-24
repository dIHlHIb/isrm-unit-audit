/* Independent conservative forward balance. Concentrations multiplied by a
   constant horizontal area. Each directed flux leaves one box and enters the
   next or exits through a fully absorbing open boundary. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>
#include <assert.h>
#define NX 108
#define NY 84
#define L 27
#define M (NX*NY*L)
#define H 48000.
enum {dz,u,v,w,ud,vd,kh,kz,cu,cd,chem,pwet,gwet,pdry,gdry};
static double a[15][M], src[M/L], escape[M], diag[M], low[M], high[M], pump[M];
static double face[M][4], piv[M], below[M], gnd[M];
typedef struct {double x[3];} trio;
static trio sol[M], oxid[M], force[M];
static const int off[4]={-NY*L,NY*L,-L,L};
static double harmonic(double x,double y){return 2*x*y/(x+y);}
static void openedge(int i, double vel){escape[i]+=vel; diag[i]+=vel;}
static void make(void){
 for(int i=0;i<M;i++){
   int z=i%L; double d=a[dz][i];
   for(int h=0;h<2;h++){
     int j=i+off[2*h+1], ipos=h?(i/L)%NY:i/(NY*L);
     double mix=a[ud+h][i]+a[kh][i]/H;
     if(ipos==0)openedge(i,(mix+fmax(0,-a[u+h][i]))*d/H);
     if(ipos==(h?NY:NX)-1)openedge(i,(mix+fmax(0,a[u+h][i]))*d/H);
     else {
       double f=a[u+h][j], s=a[ud+h][j]+harmonic(a[kh][i],a[kh][j])/H;
       double pos=(s+fmax(0,f))*d/H,neg=(s+fmax(0,-f))*d/H;
       diag[i]+=pos;face[j][2*h]=pos;
       diag[j]+=neg;face[i][2*h+1]=neg;
     }
   }
   if(z==L-1)openedge(i,a[kz][i]/d+fmax(0,a[w][i]));
   else{
     int j=i+1;
     double s=harmonic(a[kz][i],a[kz][j])*2/(d+a[dz][j]);
     low[j]=s+fmax(0,a[w][j]);
     high[i]=s+fmax(0,-a[w][j])+a[cd][j]*a[dz][j];
     diag[i]+=low[j];diag[j]+=high[i];
   }
   if(z){pump[i]=a[cu][i]*d;diag[i-z]+=pump[i];}
 }
}
static double loss(int i,int gas){
 return fmax(0,a[gas?gwet:pwet][i])*a[dz][i]+(i%L==0?a[gas?gdry:pdry][i]:0);
}
static void pause_if_needed(void){
 static clock_t last=0; clock_t now=clock();
 double t=(double)(now-last)/CLOCKS_PER_SEC;
 if(t>.012){
   for(double t0=39*t;t0>0;t0-=0.5)usleep((unsigned)(1e6*fmin(.5,t0)));
   last=clock();
 }
}
static void solve(int species){
 int gas=species==0;
 /* Eliminate the vertical column top down. Each reduced equation links
    a layer to its immediate lower neighbor and the surface cell. */
 for(int i=M-1;i>=0;i--){
   double t=diag[i]+loss(i,gas)+(gas?a[chem][i]*a[dz][i]:0), b=pump[i];
   if(i%L<L-1){t-=high[i]*below[i+1];b+=high[i]*gnd[i+1];}
   if(i%L==0)t-=b;
   assert(t>0);
   piv[i]=1/t;below[i]=low[i]/t;gnd[i]=b/t;
   for(int h=0;h<3;h++){
      force[i].x[h]=(species==2)?oxid[i].x[h]:(i%L==h*3?src[i/L]:0);
      sol[i].x[h]=0;
   }
 }
 double err=0;
 int iter;
 for(iter=0;iter<1200;iter++){
   double inc=0;
   for(int c=0;c<M;c+=L){
     trio r[L];
     for(int z=L-1;z>=0;z--){
       int i=c+z;
       r[z]=force[i];
       for(int j=0;j<4;j++)if(face[i][j]){
         for(int h=0;h<3;h++)r[z].x[h]+=face[i][j]*sol[i+off[j]].x[h];
       }
       for(int h=0;h<3;h++){
         if(z<L-1)r[z].x[h]+=high[i]*r[z+1].x[h];
         r[z].x[h]*=piv[i];
       }
     }
     for(int i=c;i<c+L;i++)for(int h=0;h<3;h++){
       double x=r[i-c].x[h];
       if(i>c)x+=below[i]*sol[i-1].x[h]+gnd[i]*sol[c].x[h];
       double delta=(x-sol[i].x[h])*1.24;
       sol[i].x[h]+=delta;inc+=fabs(delta)*diag[i];
     }
     if((c/L)%2048==0)pause_if_needed();
   }
   err=inc;
   if(inc<1e-8)break;
 }
 assert(err<1e-8);
 for(int h=0;h<3;h++){
   double input=0,ex=0,dep=0,rx=0,dry=0,burden=0,res=0;
   for(int i=0;i<M;i++){
     int z=i%L;double x=sol[i].x[h], q=force[i].x[h];
     assert(isfinite(x)&&x>=-1e-11);
     input+=q;ex+=x*escape[i];dep+=x*loss(i,gas);
     if(gas){oxid[i].x[h]=x*a[chem][i]*a[dz][i];rx+=oxid[i].x[h];}
     if(!z){dry+=x*a[gas?gdry:pdry][i];burden+=x*a[dz][i];}
     double b=q-x*(diag[i]+loss(i,gas))-(gas?oxid[i].x[h]:0);
     if(z)b+=pump[i]*sol[i-z].x[h]+low[i]*sol[i-1].x[h];
     if(z<L-1)b+=high[i]*sol[i+1].x[h];
     for(int j=0;j<4;j++)if(face[i][j])b+=face[i][j]*sol[i+off[j]].x[h];
     res+=fabs(b);
   }
   printf("%d,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",species,h,iter,input,ex,dep,rx,burden,dry,input-ex-dep-rx,res);
   fflush(stdout);
   assert(fabs(input-ex-dep-rx)<input*1e-3 && res<input*1e-4);
 }
}
int main(){
 FILE *f=fopen("results/grid.bin","rb");assert(f&&fread(a,sizeof(a),1,f)==1);fclose(f);
 f=fopen("results/forcing.bin","rb");assert(f&&fread(src,sizeof(src),1,f)==1);fclose(f);
 make();
 puts("tracer,h,iteration,input,export,dep,oxidized,burden,dry,closure,l1_residual");
 for(int k=0;k<3;k++)solve(k);
 return 0;
}
