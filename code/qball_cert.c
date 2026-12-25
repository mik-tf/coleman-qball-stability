/* qball_cert.c : validated bounds for the radial ground state of
     F(h;mu) = -Lap h + h - 2 h^3 + mu h^5 = 0   on R^3,   0 <= mu < 3/4.
   Floating point part (round to nearest): multiple shooting for the jet
   h + d h_1 + d^2 h_2 + ...   in the scaled parameter d = (mu-mu_c)/S.
   Rigorous part (round upward, intervals stored as (-lo,hi)): residual of the
   piecewise Hermite interpolant, spectral gap, Newton-Kantorovich radius,
   and bounds for P = int h^2 r^2 dr, P', P'' and B = int h^6 r^2 dr.
   All norms are radial norms (weight r^2 dr, no factor 4 pi).
   No libm, no FMA, no sqrt instruction, no x87.                             */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define J 6                 /* Taylor coefficients per node: degree 2J-1 = 11 */
#define D (2*J)             /* number of monomial coefficients               */
#define NT 20               /* order of the floating point Taylor steps      */
#define M 4                 /* jet orders 0..M-1                             */
#define NMAX 1200

#include "iv.h"

/* ------------------------------------------------- floating point part --- */
typedef struct { int n; double r[NMAX+1]; double a[NMAX+1][M][NT+2]; double mu,S; int ok; } Sol;
/* a[i][k][j]: j-th Taylor coefficient at node i of jet order k */

static void taylor(double r0,double mu,double S,int nj,double a[M][NT+2]){
  /* a[k][0],a[k][1] given ; r h'' + 2h' = r f(h), f = h-2h^3+mu h^5 */
  double q[M][NT+2],c[M][NT+2],f[M][NT+2],h5; int j,k,i,l;
  for(j=0;j<=NT;j++){
    if(j>=2) { /* a[.][j] from f_{j-2}, f_{j-3} */
      for(k=0;k<nj;k++){
        if(r0!=0) a[k][j]=(r0*f[k][j-2]+(j>=3?f[k][j-3]:0.0)-(double)(j*(j-1))*a[k][j-1])/(r0*(double)(j*(j-1)));
        else a[k][j]=f[k][j-2]/(double)(j*(j+1));
      } }
    for(k=0;k<nj;k++){ double s=0; for(l=0;l<=k;l++) for(i=0;i<=j;i++) s+=a[l][i]*a[k-l][j-i]; q[k][j]=s; }
    for(k=0;k<nj;k++){ double s=0; for(l=0;l<=k;l++) for(i=0;i<=j;i++) s+=a[l][i]*q[k-l][j-i]; c[k][j]=s; }
    { double h5p=0;
    for(k=0;k<nj;k++){ double s=0; for(l=0;l<=k;l++) for(i=0;i<=j;i++) s+=q[l][i]*c[k-l][j-i]; h5=s;
      f[k][j]=a[k][j]-2*c[k][j]+mu*h5+(k>0?S*h5p:0.0); h5p=h5; } }
  }
}
static void tangent(double r0,double mu,const double *a,double b[NT+2]){
  double q[NT+2],g[NT+2],f[NT+2]; int j,i;
  for(j=0;j<=NT;j++){
    if(j>=2){ if(r0!=0) b[j]=(r0*f[j-2]+(j>=3?f[j-3]:0.0)-(double)(j*(j-1))*b[j-1])/(r0*(double)(j*(j-1)));
              else b[j]=f[j-2]/(double)(j*(j+1)); }
    { double s=0; for(i=0;i<=j;i++) s+=a[i]*a[j-i]; q[j]=s; }
    { double s=0; for(i=0;i<=j;i++) s+=q[i]*q[j-i]; g[j]=(j==0?1.0:0.0)-6*q[j]+5*mu*s; }
    { double s=0; for(i=0;i<=j;i++) s+=g[i]*b[j-i]; f[j]=s; } }
}
static void ev(const double *a,double x,double *v,double *dv){ double s=0,t=0; int j;
  for(j=NT;j>=0;j--){ t=t*x+s; s=s*x+a[j]; } *v=s; *dv=t; }

#define BW 4
static double band[2*NMAX+4][3*BW+1]; static int piv[2*NMAX+4];
static int blu(int N){ int i,j,k; 
  for(k=0;k<N;k++){ int p=k; double m=0; for(i=k;i<N&&i<=k+BW;i++){ double v=band[i][k-i+BW]; if(v<0)v=-v; if(v>m){m=v;p=i;} }
    piv[k]=p; if(m==0) return 0;
    if(p!=k) for(j=k;j<N&&j<=k+2*BW;j++){ double t=band[k][j-k+BW]; band[k][j-k+BW]=band[p][j-p+BW]; band[p][j-p+BW]=t; }
    for(i=k+1;i<N&&i<=k+BW;i++){ double l=band[i][k-i+BW]/band[k][BW]; band[i][k-i+BW]=l;
      if(l!=0) for(j=k+1;j<N&&j<=k+2*BW;j++) band[i][j-i+BW]-=l*band[k][j-k+BW]; } }
  return 1; }
static void bsol(int N,double *x){ int i,j,k;
  for(k=0;k<N;k++){ int p=piv[k]; if(p!=k){ double t=x[k]; x[k]=x[p]; x[p]=t; }
    for(i=k+1;i<N&&i<=k+BW;i++) x[i]-=band[i][k-i+BW]*x[k]; }
  for(k=N-1;k>=0;k--){ double s=x[k]; for(j=k+1;j<N&&j<=k+2*BW;j++) s-=band[k][j-k+BW]*x[j]; x[k]=s/band[k][BW]; } }

/* residual of jet order k into x (rows: 0: h'_0 ; 2i+1,2i+2: matching ; last: tail) */
static void shoot_res(Sol *s,int k,double *x){ int i,n=s->n; 
  x[0]=-s->a[0][k][1];
  for(i=0;i<n;i++){ double v,dv; taylor(s->r[i],s->mu,s->S,k+1,s->a[i]); ev(s->a[i][k],s->r[i+1]-s->r[i],&v,&dv);
    x[2*i+1]=v-s->a[i+1][k][0]; x[2*i+2]=dv-s->a[i+1][k][1]; }
  x[2*n+1]=-(s->r[n]*s->a[n][k][1]+(1+s->r[n])*s->a[n][k][0]); }
static void setb(int i,int j,double v){ band[i][j-i+BW]=v; }
static int newton(Sol *s){ static double x[2*NMAX+4]; int it,i,k,n=s->n,N=2*n+2; double last=1e300;
  for(it=0;it<40;it++){ double e=0; 
    shoot_res(s,0,x);
    memset(band,0,sizeof(double)*(size_t)(3*BW+1)*(size_t)N);
    setb(0,1,1.0);
    for(i=0;i<n;i++){ double b[NT+2],v,dv; int c; for(c=0;c<2;c++){ b[0]=c==0; b[1]=c==1; tangent(s->r[i],s->mu,s->a[i][0],b); ev(b,s->r[i+1]-s->r[i],&v,&dv);
        setb(2*i+1,2*i+c,-v); setb(2*i+2,2*i+c,-dv); }
      setb(2*i+1,2*i+2,1.0); setb(2*i+2,2*i+3,1.0); }
    setb(2*n+1,2*n,1+s->r[n]); setb(2*n+1,2*n+1,s->r[n]);
    if(!blu(N)) return 0;
    bsol(N,x);
    for(i=0;i<N;i++){ double t=x[i]<0?-x[i]:x[i]; if(t>e) e=t; }
    if(!(e<1.5)) return 0;
    for(i=0;i<=n;i++){ s->a[i][0][0]+=x[2*i]; s->a[i][0][1]+=x[2*i+1]; }
    if(e<1e-9 && (e>=0.25*last||e<1e-15)) break; last=e; }
  if(it==40) return 0;
  if(!(s->a[0][0][0]>1.0)) return 0;
  for(k=1;k<M;k++){ int rep; for(i=0;i<=n;i++){ s->a[i][k][0]=0; s->a[i][k][1]=0; }
    for(rep=0;rep<2;rep++){ shoot_res(s,k,x); bsol(N,x); for(i=0;i<=n;i++){ s->a[i][k][0]+=x[2*i]; s->a[i][k][1]+=x[2*i+1]; } } }
  for(i=0;i<=n;i++) taylor(s->r[i],s->mu,s->S,M,s->a[i]);
  return 1; }

/* value and slope of a previous solution at radius r and parameter mu */
static void guess(const Sol *s,double r,double mu,double *v,double *dv){ int i=0,k; double d=(mu-s->mu)/s->S,pw=1; *v=0;*dv=0;
  double R=s->r[s->n];
  if(r>=R){ double x=r-R,e=1,u=x/64; int q; double t=1; for(q=20;q>=1;q--) t=1-u*t/q; for(q=0;q<6;q++) t*=t; e=t;
    for(k=0;k<M;k++){ double A=R*s->a[s->n][k][0]; *v+=pw*A*e/r; pw*=d; } *dv=-(*v)*(1+1/r); return; }
  { int l=0,u=s->n; while(u-l>1){ int m=(l+u)/2; if(s->r[m]<=r) l=m; else u=m; } i=l; if(r-s->r[l]>s->r[u]-r) i=u; }
  for(k=0;k<M;k++){ double a,b; ev(s->a[i][k],r-s->r[i],&a,&b); *v+=pw*a; *dv+=pw*b; pw*=d; } }

static int REF=0;   /* mesh refinement level: widths divided by 2^REF */
static double TAILH=1e-5;
static int build(Sol *s,const Sol *p,double mu,double S){ /* mesh from p, then newton */
  double r=0,rin,wf=1.0; int i,k; double v,dv,h0; for(i=0;i<REF;i++) wf*=0.5;
  guess(p,0,mu,&h0,&dv);
  rin=0; if(mu>0.45){ while(rin<200){ guess(p,rin,mu,&v,&dv); if(v<0.97*h0) break; rin+=0.25; } rin=rin>2?rin-2:0; { int q=(int)rin; rin=q; } }
  s->n=0; s->r[0]=0; s->mu=mu; s->S=S;
  while(1){ double w;
    if(mu<=0.45) w = (r<1&&mu<0.12)?0.03125:r<1.5?0.0625:(r<4?0.125:0.25);
    else w = r<rin?0.5:(0.125);
    if(mu>0.45 && r>=rin){ guess(p,r,mu,&v,&dv); if(v<0.05) w=0.25; { double q=r/w; if((double)(int)q!=q) w=0.125; } }
    w*=wf; r+=w; s->n++; if(s->n>=NMAX) return 0; s->r[s->n]=r;
    { double q=r*4; if((double)(int)q==q){ guess(p,r,mu,&v,&dv); if(v<TAILH && r>3) break; } } }
  for(i=0;i<=s->n;i++) for(k=0;k<M;k++){ s->a[i][k][0]=s->a[i][k][1]=0; }
  for(i=0;i<=s->n;i++){ guess(p,s->r[i],mu,&v,&dv); s->a[i][0][0]=v; s->a[i][0][1]=dv; }
  s->ok=newton(s); return s->ok; }

static void start0(Sol *s){ /* mu=0 : bisection on h(0), then multiple shooting */
  double a=2.0,b=4.0; int it,i; double S=1.0/1024; 
  static double A[M][NT+2];
  for(it=0;it<60;it++){ double c=0.5*(a+b),r=0,v=c,dv=0; int st=0;
    while(r<20){ A[0][0]=v; A[0][1]=dv; taylor(r,0,S,1,A); ev(A[0],0.0625,&v,&dv); r+=0.0625; if(v<0){st=1;break;} if(dv>0){st=-1;break;} }
    if(st==1) b=c; else a=c; }
  s->mu=0; s->S=S; s->n=0; { double r=0; s->r[0]=0; while(r<10){ r+=0.0625; s->n++; s->r[s->n]=r; } }
  { double v=a,dv=0; for(i=0;i<=s->n;i++){ int k; for(k=0;k<M;k++) s->a[i][k][0]=s->a[i][k][1]=0;
      if(s->r[i]<=6){ s->a[i][0][0]=v; s->a[i][0][1]=dv; A[0][0]=v; A[0][1]=dv; taylor(s->r[i],0,S,1,A); ev(A[0],0.0625,&v,&dv); }
      else { s->a[i][0][0]=s->a[i-1][0][0]*0.93; s->a[i][0][1]=-s->a[i][0][0]*1.1; } } }
  s->ok=newton(s); if(!s->ok){ fprintf(stderr,"start failed\n"); exit(2);} }

/* ------------------------------------------------------- rigorous part --- */
typedef struct { I P,P1,P2,B; double lam1,lam2,rho,rad,supu,l2u,K; int fail; } Cert;

/* monomial coefficients on t in [-1,1] of the Hermite interpolant with Taylor
   data aL[j],aR[j] (doubles, coefficient of (r-r_i)^j), half width s (dyadic) */
static void herm(const double *aL,const double *aR,double s,I *c){
  I d[D]; int i,j; double p=1; I nw[D]; I L[J],R[J];
  for(j=0;j<J;j++){ L[j]=mul(mk(aL[j]),mk(p)); R[j]=mul(mk(aR[j]),mk(p)); p*=s; }
  /* confluent divided differences on J copies of -1 then J copies of +1 */
  for(i=0;i<J;i++){ d[i]=L[0]; d[J+i]=R[0]; }
  nw[0]=d[0];
  for(j=1;j<D;j++){ for(i=0;i<D-j;i++){ int l=i,r=i+j; 
      if(r<J) d[i]=L[j]; else if(l>=J) d[i]=R[j]; else d[i]=scl(sub(d[i+1],d[i]),0.5); } nw[j]=d[0]; }
  /* expand Newton form: nodes -1 (J times), +1 (J times) */
  for(i=0;i<D;i++) c[i]=mk(0); c[0]=nw[D-1];
  for(j=D-2;j>=0;j--){ I x0 = j<J? mk(1.0):mk(-1.0); /* multiply by (t - node_j) = t + x0 */
    for(i=D-1;i>=1;i--) c[i]=add(c[i-1], j<J? c[i]:neg(c[i])); (void)x0; c[0]= j<J? c[0]:neg(c[0]); c[0]=add(c[0],nw[j]); }
}
static void conv(const I *a,int na,const I *b,int nb,I *c){ /* c += a*b */ int i,j; for(i=0;i<na;i++) for(j=0;j<nb;j++) c[i+j]=add(c[i+j],mul(a[i],b[j])); }
static double supn(const I *a,int n){ double s=0; int i; for(i=0;i<n;i++) s+=mag(a[i]); return s; }
static I integ(const I *a,int n){ I s=mk(0); int i; for(i=0;i<n;i+=2) s=add(s,divi(scl(a[i],2.0),mk((double)(i+1)))); return s; }
static void mulr(const I *a,int n,double c,double s,I *o){ /* o = (c + s t) a , n -> n+1 */ int i; 
  for(i=0;i<=n;i++){ I v=mk(0); if(i<n) v=scl(a[i],c); if(i>0) v=add(v,scl(a[i-1],s)); o[i]=v; } }
/* coefficients (upper bounds) of |2 A^3| c3 + (mu+S d) A^5 c5, A nonneg poly of M coeffs */
#define LC (5*(M-1)+2)
static void crude35(const double *A,double mu,double S,double c3,double c5,double *o,double *A2o,double *A4o){
  double A2[2*M-1],A3[3*M-2],A4[4*M-3],A5[5*M-4]; int i,j; 
  memset(A2,0,sizeof A2);memset(A3,0,sizeof A3);memset(A4,0,sizeof A4);memset(A5,0,sizeof A5);
  for(i=0;i<M;i++)for(j=0;j<M;j++)A2[i+j]+=A[i]*A[j];
  for(i=0;i<M;i++)for(j=0;j<2*M-1;j++)A3[i+j]+=A[i]*A2[j];
  for(i=0;i<2*M-1;i++)for(j=0;j<2*M-1;j++)A4[i+j]+=A2[i]*A2[j];
  for(i=0;i<M;i++)for(j=0;j<4*M-3;j++)A5[i+j]+=A[i]*A4[j];
  for(i=0;i<LC;i++)o[i]=0;
  for(i=0;i<3*M-2;i++)o[i]+=2*A3[i]*c3;
  for(i=0;i<5*M-4;i++){o[i]+=mu*A5[i]*c5;o[i+1]+=S*A5[i]*c5;}
  if(A2o)memcpy(A2o,A2,sizeof A2); if(A4o)memcpy(A4o,A4,sizeof A4); }

static I Hp[NMAX][M][D]; static I V0[NMAX][4*D-3]; static double dV[NMAX]; static double hmin[NMAX];
static double az[NMAX+1][NT+2];
static int DEBUG=0;

/* supersolution test of lambda_2 >= Lam ; z''=(1+V-Lp) z in floating point */
static void zstep(const Sol *s,int i,double Lp,double z,double dz,double *out){ /* Taylor coeffs of z at node i */
  const double *a=s->a[i][0]; double q[NT+2],u[NT+2]; int j,k; out[0]=z; out[1]=dz;
  for(j=0;j<=NT-2;j++){ double t=0; for(k=0;k<=j;k++) t+=a[k]*a[j-k]; q[j]=t; t=0; for(k=0;k<=j;k++) t+=q[k]*q[j-k]; u[j]=(j==0?1-Lp:0.0)-6*q[j]+5*s->mu*t;
    t=0; for(k=0;k<=j;k++) t+=u[k]*out[j-k]; out[j+2]=t/(double)((j+2)*(j+1)); } out[NT+1]=0; }
static void szfloat(const Sol *s,double Lp,int *pi0,double *pb,double *pk){ 
  static double z1[NMAX+1][NT+2],z2[NMAX+1][NT+2]; int i,n=s->n,e1=n,e2=0,i0; double w=s->r[1],b,V=0,k; 
  { double x=s->a[0][0][0]; x*=x; V=6*x; if(s->mu*x>0.6) V=1.8/s->mu; b=(V-1+Lp)/6*1.02+0.02; if(b<0.02)b=0.02; }
  /* y = 1 - b r^2 on the first element, z = r y */
  { double z=w*(1-b*w*w),dz=1-3*b*w*w; for(i=1;i<=n;i++){ zstep(s,i,Lp,z,dz,z1[i]); if(i==n) break; ev(z1[i],s->r[i+1]-s->r[i],&z,&dz); if(z<=0){ e1=i; break; } 
     if(z>1e100||dz>1e100){ e1=i; break; } } }
  k=sqrtf64(1-Lp)*0.999; { double z=1,dz=-k; for(i=n;i>=1;i--){ zstep(s,i,Lp,z,dz,z2[i]); if(i==1) break; ev(z2[i],s->r[i-1]-s->r[i],&z,&dz); if(z<=0){ e2=i; break; } if(z>1e200) {e2=i;break;} } }
  *pb=b; *pk=k;
  if(e2+1>e1){ *pi0=-1; return; }
  /* choose split maximizing distance to both zeros */ i0=(e1+e2)/2; if(i0<1)i0=1; if(i0>n)i0=n; if(i0>e1) i0=e1; if(e2==0 && i0>n) i0=n;
  for(i=1;i<=i0;i++) memcpy(az[i],z1[i],sizeof az[i]);
  *pi0=i0; { static double keep[NT+2]; memcpy(keep,z2[i0],sizeof keep); for(i=i0+1;i<=n;i++) memcpy(az[i],z2[i],sizeof az[i]); memcpy(az[0],keep,sizeof keep); } }

static int szcheck(const Sol *s,double Lam,double Lp,int i0,double b,double kap){ int i,j,n=s->n; double w=s->r[1];
  /* first element: y=1-b r^2 : 6b + (1+V-Lam) y >= 0 with |V|<= Vm, y in (0,1] */
  { double xm=0,Vm,q; q=supn(Hp[0][0],D); xm=q*q; Vm=6*xm; if(s->mu>0&&mlo(s->mu,xm)>0.6) Vm=1.8000000000000003/s->mu; Vm+=dV[0]; 
    if(!(mlo(6.0,b)>=Vm-1+Lam)) {if(DEBUG)printf("sz first %g %g\n",6*b,Vm-1+Lam);return 0;} if(!(b*w*w<1)) return 0; }
  for(i=1;i<n;i++){ I z[D],e[5*D]; double hs=0.5*(s->r[i+1]-s->r[i]),zl,er; const double *L=(i==i0)?az[0]:az[i],*R=az[i+1]; if(i+1==i0+1&&i<i0) R=az[i+1];
    double LL[J]; for(j=0;j<J;j++) LL[j]=L[j];
    herm(LL,R,hs,z);
    zl=0; { double sp=0; for(j=1;j<D;j++) sp+=mag(z[j]); zl=-(z[0].n+sp); } if(!(zl>0)) {if(DEBUG)printf("sz pos i=%d i0=%d n=%d zl=%g\n",i,i0,n,zl);return 0;}
    for(j=0;j<5*D;j++) e[j]=mk(0);
    conv(V0[i],4*D-3,z,D,e);
    { I c=add(mk(1.0),neg(mk(Lp))); for(j=0;j<D;j++) e[j]=add(e[j],mul(c,z[j])); }
    { I s2=inv(mk(hs*hs)); for(j=2;j<D;j++) e[j-2]=sub(e[j-2],mul(scl(z[j],(double)(j*(j-1))),s2)); }
    er=supn(e,5*D-4);
    /* need (Lp-Lam-dV) z >= er */
    { double m=-(-Lp+Lam+dV[i]); if(!(m>0)||!(mlo(m,zl)>=er)) {if(DEBUG)printf("sz er i=%d m=%g zl=%g er=%g\n",i,m,zl,er);return 0;} } }
  /* junction at r_1: z(r1)=w(1-b w^2) , z' = 1-3 b w^2 up to scaling: z1[1] data are doubles close to these;
     admissible iff z'(r1+)/z(r1) <= (1-3bw^2)/(w(1-bw^2)) */
  { I b2=mul(mul(mk(b),mk(w)),mk(w)); I num=sub(mk(1.0),scl(b2,3.0)), den=mul(mk(w),sub(mk(1.0),b2));
    const double *q=az[1]; I lhs=mul(mk(q[1]),den), rhs=mul(mk(q[0]),num); if(!(lhs.h<=lo(rhs))) {if(DEBUG)printf("sz junction %g\n",lhs.h-lo(rhs));return 0;} }
  /* tail: z = z_n e^{-kap x}: z'(Rm-) >= -kap z , 1+V-Lam-kap^2>=0, V >= -6 h^2 with |h|<=M/R in tail */
  { double z=az[n][0],dz=az[n][1]; I t=add(mk(dz),mul(mk(kap),mk(z))); if(!(z>0)||!(lo(t)>=0)) {if(DEBUG)printf("sz tail junction\n");return 0;} }
  return 1; }

static double EXTRA; /* tail bound M */
static void certify(const Sol *s,double d,int wantB,Cert *C){ int i,j,k,l,n=s->n; double R=s->r[n];
  double mu=s->mu,S=s->S,mut=mu+S*d; /* >= mu */
  double F0=0,F1=0,F2=0, A0=0,Q1max=0,Q2max=0,fH=0,Vup=0,xmax=0; double dp[LC+1];
  I Pk[M]; double Pcr[2*M-1]; I B=mk(0); I I0k[M],I2k[M]; double TM[M]={0};
  C->fail=1;
  dp[0]=1; for(i=1;i<=LC;i++) dp[i]=dp[i-1]*d;
  for(k=0;k<M;k++){ Pk[k]=mk(0); I0k[k]=mk(0); I2k[k]=mk(0);} for(k=0;k<2*M-1;k++) Pcr[k]=0;
  for(i=0;i<n;i++){ double hs=0.5*(s->r[i+1]-s->r[i]),rc=0.5*(s->r[i+1]+s->r[i]),r1=s->r[i+1]; /* exact dyadic */
    I q[M][2*D-1],c[M][3*D-2],f[M][5*D-4]; double A[M],o[LC],A2[2*M-1],A4[4*M-3]; I ish=inv(mk(hs));
    double e0=0,e1=0,e2=0,wd=2*hs;
    for(k=0;k<M;k++){ herm(s->a[i][k],s->a[i+1][k],hs,Hp[i][k]); A[k]=supn(Hp[i][k],D); }
    memset(q,0,sizeof q);memset(c,0,sizeof c);memset(f,0,sizeof f);
    for(k=0;k<M;k++) for(l=0;2*l<=k;l++){ if(2*l==k) conv(Hp[i][l],D,Hp[i][l],D,q[k]); else { I t[D]; for(j=0;j<D;j++) t[j]=scl(Hp[i][l][j],2.0); conv(t,D,Hp[i][k-l],D,q[k]); } }
    for(k=0;k<M;k++) for(l=0;l<=k;l++) conv(q[l],2*D-1,Hp[i][k-l],D,c[k]);
    for(k=0;k<M;k++) for(l=0;l<=k;l++) conv(c[l],3*D-2,q[k-l],2*D-1,f[k]);
    crude35(A,mu,S,r1,r1,o,A2,A4);
    for(k=0;k<M;k++){ I y[5*D-4],ry[5*D-3]; double sp;
      for(j=0;j<5*D-4;j++){ I v=scl(f[k][j],mu); if(k>0) v=add(v,scl(f[k-1][j],S)); if(j<3*D-2) v=sub(v,scl(c[k][j],2.0)); if(j<D) v=add(v,Hp[i][k][j]); y[j]=v; }
      mulr(y,5*D-4,rc,hs,ry);
      /* - (r h'' + 2 h') : h'' = sum j(j-1)c_j t^{j-2}/hs^2 , r = rc+hs t */
      for(j=2;j<D;j++){ I v=mul(mul(scl(Hp[i][k][j],(double)(j*(j-1))),ish),ish); ry[j-2]=sub(ry[j-2],scl(v,rc)); ry[j-1]=sub(ry[j-1],scl(v,hs)); }
      for(j=1;j<D;j++){ I v=mul(scl(Hp[i][k][j],(double)(2*j)),ish); ry[j-1]=sub(ry[j-1],v); }
      sp=supn(ry,5*D-3); if(DEBUG>1&&k<3) printf("  el %d r=%.3f k=%d res %.3e A %.3e\n",i,s->r[i],k,sp,A[k]);
      e0+=sp*dp[k]; if(k>=1) e1+=k*sp*dp[k-1]; if(k>=2) e2+=k*(k-1)*sp*dp[k-2]; }
    for(k=M;k<LC;k++){ e0+=o[k]*dp[k]; e1+=(double)k*o[k]*dp[k-1]; e2+=(double)(k*(k-1))*o[k]*dp[k-2]; }
    F0+=wd*e0*e0; F1+=wd*e1*e1; F2+=wd*e2*e2;
    /* sup bounds */
    { double a0=0,a1=0,a2=0; for(k=0;k<M;k++){ a0+=A[k]*dp[k]; if(k) a1+=k*A[k]*dp[k-1]; if(k>1) a2+=k*(k-1)*A[k]*dp[k-2]; }
      if(a0>A0)A0=a0; if(a1>Q1max)Q1max=a1; if(a2>Q2max)Q2max=a2; { double t=a0+2*a0*a0*a0+mut*a0*a0*a0*a0*a0; fH+=wd*r1*r1*t*t; }
      { double sp=0,sk=0; for(j=1;j<D;j++) sp+=mag(Hp[i][0][j]); for(k=1;k<M;k++) sk+=A[k]*dp[k]; hmin[i]=-(Hp[i][0][0].n+sp+sk); } }
    /* V0 and variation of V */
    for(j=0;j<4*D-3;j++) V0[i][j]=mk(0); conv(q[0],2*D-1,q[0],2*D-1,V0[i]); for(j=0;j<4*D-3;j++){ V0[i][j]=scl(scl(V0[i][j],5.0),mu); if(j<2*D-1) V0[i][j]=sub(V0[i][j],scl(q[0][j],6.0)); }
    { double t=0; for(k=1;k<4*M-3;k++) t+=5*mu*A4[k]*dp[k]; for(k=0;k<4*M-3;k++) t+=5*S*A4[k]*dp[k+1]; for(k=1;k<2*M-1;k++) t+=6*A2[k]*dp[k]; dV[i]=t; }
    /* P_k */
    for(k=0;k<M;k++){ I a[2*D],b[2*D+1]; mulr(q[k],2*D-1,rc,hs,a); mulr(a,2*D,rc,hs,b); Pk[k]=add(Pk[k],scl(integ(b,2*D+1),hs)); }
    for(k=M;k<2*M-1;k++) Pcr[k]+=wd*r1*r1*A2[k];
    if(wantB){ I a[6*D-5],b[6*D-4],e[6*D-3]; for(j=0;j<6*D-5;j++) a[j]=mk(0); conv(c[0],3*D-2,c[0],3*D-2,a); mulr(a,6*D-5,rc,hs,b); mulr(b,6*D-4,rc,hs,e); B=add(B,scl(integ(e,6*D-3),hs)); }
    for(k=0;k<M;k++){ I y[D-1],a[2*D-3],b[2*D-2],e[2*D-1]; for(j=1;j<D;j++) y[j-1]=mul(scl(Hp[i][k][j],(double)j),ish);
      for(j=0;j<2*D-3;j++) a[j]=mk(0); conv(y,D-1,y,D-1,a); I0k[k]=add(I0k[k],scl(integ(a,2*D-3),hs)); mulr(a,2*D-3,rc,hs,b); mulr(b,2*D-2,rc,hs,e); I2k[k]=add(I2k[k],scl(integ(e,2*D-1),hs)); }
    }
  /* tail r h_k = (A_k + B_k x) e^{-x} */
  { I TA[M],TB[M]; double Mk[M],o[LC],m0=0,t0=0,t1=0,t2=0,iR=1.0/R; 
    for(k=0;k<M;k++){ I a0=mk(s->a[n][k][0]),a1=mk(s->a[n][k][1]); TA[k]=mul(mk(R),a0); TB[k]=add(add(mul(mk(R),a1),a0),TA[k]); Mk[k]=mag(TA[k])+mag(TB[k]); m0+=Mk[k]*dp[k]; }
    crude35(Mk,mu,S,iR*iR,iR*iR*iR*iR,o,0,0); 
    /* |nonlinear part| <= coefficient * e^{-x} * max((a+bx)^2 e^{-2x})<=.. bounded by o[k] e^{-x}: (a+bx)^3 e^{-3x}<= (a+b)^3 e^{-x} since (1+x)^3 e^{-2x} <= 1.4 ; factor 1.5 */
    for(k=0;k<LC;k++){ double v=1.5*o[k]+(k<M?2*mag(TB[k]):0.0); t0+=v*dp[k]; if(k)t1+=k*v*dp[k-1]; if(k>1)t2+=(double)(k*(k-1))*v*dp[k-2]; }
    F0+=0.5*t0*t0; F1+=0.5*t1*t1; F2+=0.5*t2*t2;
    fH+=1.25*(m0+t0)*(m0+t0);
    EXTRA=m0*iR; if(EXTRA>A0) A0=EXTRA;
    { double u1=0,u2=0; for(k=1;k<M;k++){ u1+=k*Mk[k]*iR*dp[k-1]; if(k>1) u2+=k*(k-1)*Mk[k]*iR*dp[k-2]; TM[k]=Mk[k]; }
      if(u1>Q1max)Q1max=u1; if(u2>Q2max)Q2max=u2; }
    for(k=0;k<M;k++) for(l=0;l<=k;l++){ I v=scl(mul(TA[l],TA[k-l]),0.5); v=add(v,scl(add(add(mul(TA[l],TB[k-l]),mul(TB[l],TA[k-l])),mul(TB[l],TB[k-l])),0.25)); Pk[k]=add(Pk[k],v); }
    for(k=M;k<2*M-1;k++) for(l=0;l<M;l++) if(k-l<M) Pcr[k]+=Mk[l]*Mk[k-l];
    if(wantB){ I v; v.n=0; v.h=1.25*m0*m0*m0*m0*m0*m0*iR*iR*iR*iR; B=add(B,v); }
    { double t=(1+iR); for(k=0;k<M;k++){ I v; v.n=0; v.h=1.25*t*t*Mk[k]*Mk[k]; I2k[k]=add(I2k[k],v); } } }
  { double rho=sq_up(F0),rho1=sq_up(F1),rho2=sq_up(F2); double psi0,psi2,lam1,num,nrmD=rho+sq_up(fH); double lam2,K,rad,L,C1,C2,C3,C4,c,l2u;
    psi0=sq_lo(lo(I0k[0])); for(k=1;k<M;k++) psi0=-(-psi0+sq_up(I0k[k].h)*dp[k]); psi2=0; for(k=0;k<M;k++) psi2+=sq_up(I2k[k].h)*dp[k];
    C->rho=rho; 
    if(!(psi0>0)) {if(DEBUG)printf("psi0\n");return;}
    num=-(-2*mlo(psi0,psi0)+rho*nrmD); if(!(num>0)) {if(DEBUG)printf("num %g %g %g\n",num,rho,nrmD);return;}
    lam1=-((-num)/(psi2*psi2)); C->lam1=lam1;
    /* lambda_2 */
    { static const double LL[]={0.80,0.70,0.60,0.50,0.40,0.30,0.20}; int q; lam2=0; for(q=0;q<7;q++){ double Lp=LL[q],Lam=LL[q]-0.05,bb,kk; int i0; double dvm=0; for(i=0;i<n;i++) if(dV[i]>dvm) dvm=dV[i];
        if(dvm>0.04) {if(DEBUG)printf("dV %g\n",dvm);break;}
        setcsr(ROUND_NEAR); szfloat(s,Lp,&i0,&bb,&kk); if(i0>0){ az[1][1]*=0.99999999999; } setcsr(ROUND_UP);
        if(DEBUG)if(DEBUG>1)printf("Lp %g i0 %d kk %g X %g\n",Lp,i0,kk,EXTRA); if(i0<0) continue;
        /* tail potential */
        { double x=6*EXTRA*EXTRA; if(!(kk*kk+Lam+x<=1.0)) continue; }
        if(szcheck(s,Lam,Lp,i0,bb,kk)){ lam2=Lam; break; } } 
      if(!(lam2>0)) return; }
    C->lam2=lam2;
    { double lam=lam1<lam2?lam1:lam2; 
      xmax=A0*A0; Vup=6*xmax; { double muL=-(-mu+S*d); if(muL>0&&mlo(muL,xmax)>0.6) Vup=1.8000000000000003/muL; }
      { double t=5*mut*xmax*xmax+(-6.0)*xmax; if(t>Vup) Vup=t; }
      K=1+Vup/lam; C->K=K;
      C1=20*mut*A0*A0*A0; if(12*A0>C1) C1=12*A0; /* |-12h+20 mu h^3| <= max */ 
      C2=6+30*mut*xmax; C3=20*mut*A0; C4=5*mut;
      rad=2*K*rho; c=0.7071067811865477*rad; L=((C4*c+C3)*c+C2)*c*c+C1*c;
      if(!(K*L<=0.5)) {if(DEBUG)printf("NK K=%g rho=%g KL=%g lam1=%g lam2=%g\n",K,rho,K*L,lam1,lam2);return;}
      /* radial spectral gap of the true operator: lam2 - l(c) > 0.749 (double 0.749 is below 0.749) */
      if(!(-(-lam2+L)>0.749)) {if(DEBUG)printf("gap lam2=%g L=%g\n",lam2,L);return;}
      C->rad=rad; C->supu=c; l2u=rad; { double m=-(-lam+L); if(m>0){ double t=rho/m; if(t<l2u) l2u=t; } } C->l2u=l2u;
      /* positivity: hmin>c up to some element, then smallness of |h| beyond */
      { int i1=0; double sm=0; while(i1<n&&hmin[i1]>c) i1++; for(i=i1;i<n;i++){ double t=supn(Hp[i][0],D); for(k=1;k<M;k++) t+=supn(Hp[i][k],D)*dp[k]; if(t>sm) sm=t; } if(EXTRA>sm) sm=EXTRA; sm+=c; if(!(i1>0&&2*sm*sm<1)) {if(DEBUG)printf("positivity\n");return;} }
      /* derivative errors, in units of the scaled parameter */
      { double lh=-(-lam+L),hm=A0+c,h4=hm*hm*hm*hm,Vp=20*mut*hm*hm*hm,Vpp=12+60*mut*hm*hm,res1,dp2,dpX,dpS,res2,dq2,nH,np,pmx,Vh=Vup+L; double nPt=0; I P,P1,P2; 
        if(12*hm>Vp) Vp=12*hm; if(!(lh>0)) {if(DEBUG)printf("lh\n");return;}
        res1=rho1+Vp*Q1max*l2u+S*5*h4*l2u; dp2=res1/lh; dpX=(1+Vh/lh)*res1; dpS=0.7071067811865477*dpX; pmx=Q1max+dpS;
        /* second derivative : L q = -(V' p^2 + 10 S h^4 p) */
        res2=rho2+Vp*Q2max*l2u+Vpp*l2u*Q1max*Q1max+Vp*(pmx+Q1max)*dp2+10*S*(4*hm*hm*hm*l2u*Q1max+h4*dp2); dq2=res2/lh;
        P=Pk[0];P1=Pk[1];P2=scl(Pk[2],2.0);
        { double x=0,y=0,z=0; for(k=1;k<M;k++) x+=mag(Pk[k])*dp[k]; for(k=2;k<M;k++) y+=k*mag(Pk[k])*dp[k-1]; for(k=3;k<M;k++) z+=k*(k-1)*mag(Pk[k])*dp[k-2];
          for(k=M;k<2*M-1;k++){ x+=Pcr[k]*dp[k]; y+=k*Pcr[k]*dp[k-1]; z+=(double)(k*(k-1))*Pcr[k]*dp[k-2]; }
          P=add(P,hull0(x)); P1=add(P1,hull0(y)); P2=add(P2,hull0(z)); }
        nH=sq_up(P.h);
        { /* norms of p~ and q~ from crude sums of L2 norms */ double t1=0,t2=0; static double L2k[M]; for(k=0;k<M;k++) L2k[k]=0; for(i=0;i<n;i++){ double w=s->r[i+1]-s->r[i],r1=s->r[i+1]; for(k=1;k<M;k++){ double t=supn(Hp[i][k],D); L2k[k]+=w*r1*r1*t*t; } }
          for(k=1;k<M;k++){ double t=sq_up(L2k[k])+1.1181*TM[k]; t1+=k*t*dp[k-1]; if(k>1) t2+=k*(k-1)*t*dp[k-2]; }
          np=t1; nPt=t2; }
        P=add(P,hull0(2*nH*l2u+l2u*l2u));
        P1=add(P1,hull0(2*(l2u*(np+dp2)+nH*dp2)));
        P2=add(P2,hull0(2*(dp2*(2*np+dp2)+l2u*(nPt+dq2)+nH*dq2)));
        { I iS=inv(mk(S)); C->P=P; C->P1=mul(P1,iS); C->P2=mul(mul(P2,iS),iS); }
        if(wantB) C->B=add(B,hull0(6*h4*l2u*(nH+l2u))); else C->B=mk(0);
        C->fail=0; } } }
}

/* ---------------------------------------------------------------- driver --- */
static Sol cur,prv;
static void hx(const char *nm,I a){ printf(" %s=[%a,%a]",nm,-a.n,a.h); }

/* criteria, everything multiplied so that no division by mu occurs
   N = mu^{-1/2} P ; mu N' sqrt(mu) = mu P' - P/2 ; mu^2 N'' sqrt(mu) = mu^2 P'' - mu P' + 3P/4 */
static int crit(I m,const Cert *C,char *which,double *marg){ I a=sub(mul(m,C->P1),scl(C->P,0.5)); I e=sub(mk(0.75),m);
  if(a.h<0){ *which='A'; *marg=-a.h/C->P.h; return 1; }
  { I x=sub(scl(mul(e,a),2.0),mul(m,C->P)); if(lo(x)>0){ *which='C'; *marg=lo(x)/(m.h*C->P.h); return 1; } }
  { I n2=add(sub(mul(mul(m,m),C->P2),mul(m,C->P1)),scl(C->P,0.75)); I x=sub(mul(C->P,n2),scl(mul(a,a),3.0)); if(lo(x)>0){ *which='B'; *marg=lo(x)/(C->P.h*C->P.h); return 1; } }
  *which='-'; *marg=0; return 0; }

static int to(double mu){ /* continuation of cur to mu in floating point */
  int g=0; while(1){ double dm=mu-cur.mu,e=0.75-cur.mu,st=0.02*e*e+ (cur.mu<0.4?0.004:0.0),t; if(dm<0) st=-st; t=(dm<0? dm<st: dm>st)?cur.mu+st:mu; prv=cur; if(!build(&cur,&prv,t,(st<0?-st:st))) { fprintf(stderr,"continuation failed at %.6f\n",t); return 0; } if(t==mu) return 1; if(++g>200000) return 0; } }

/* rigorous data at one parameter value */
static int pt(double m,Cert *C){ double e=0.75-m; REF=0; if(!to(m)) return 0; REF=1; prv=cur; if(!build(&cur,&prv,m,e*e/64)){ cur=prv; REF=0; return 0; }
  setcsr(ROUND_UP); certify(&cur,0.0,1,C); setcsr(ROUND_NEAR); REF=0; return !C->fail; }

/* The two functions whose sign changes define the critical and the absolute
   threshold at gamma = n/q (q = 0 means gamma = infinity); round-up mode.
   kind 0:  2(gamma-mu)a - mu P,  a = mu P' - P/2    (a itself if q = 0)
   kind 1:  (1+omega) mu B - 3 P, omega^2 = 1-mu/gamma (2 mu B - 3P if q = 0) */
static I om(I m,I G){ I w2=sub(mk(1.0),divi(m,G)),w; if(!(lo(w2)>0)){ fprintf(stderr,"om: nonpositive\n"); exit(3); } w.n=-sq_lo(lo(w2)); w.h=sq_up(w2.h); return w; }
static I crfun(int kind,double nn,double q,double m,const Cert *C){ I Mu=mk(m),G=mk(0);
  if(q>0) G=divi(mk(nn),mk(q));
  if(kind==0){ I a=sub(mul(Mu,C->P1),scl(C->P,0.5)); if(q==0) return a; return sub(scl(mul(sub(G,Mu),a),2.0),mul(Mu,C->P)); }
  { I w=q==0?mk(1.0):om(Mu,G); return sub(mul(add(mk(1.0),w),mul(Mu,C->B)),scl(C->P,3.0)); } }
static int bracket(int kind,double nn,double q){ static Cert C,D1; double x0=kind?0.216:0.10,x1=kind?0.24:0.115,f0,f1,del; int it; I v;
  if(!pt(x0,&C)) return 0; setcsr(ROUND_UP); v=crfun(kind,nn,q,x0,&C); setcsr(ROUND_NEAR); f0=0.5*(v.h-v.n);
  for(it=0;it<12;it++){ double x2; if(!pt(x1,&C)) return 0; setcsr(ROUND_UP); v=crfun(kind,nn,q,x1,&C); setcsr(ROUND_NEAR); f1=0.5*(v.h-v.n);
    x2=x1-f1*(x1-x0)/(f1-f0); x0=x1; f0=f1; if(x2<0.05)x2=0.05; if(x2>0.7)x2=0.7; x1=x2; if((x1-x0)*(x1-x0)<1e-24) break; }
  for(del=0x1p-34;del<1e-4;del*=2){ I l,r; double a=x1-del,b=x1+del;
    if(!pt(a,&C)) return 0; setcsr(ROUND_UP); l=crfun(kind,nn,q,a,&C); setcsr(ROUND_NEAR); if(!(l.h<0)) continue;
    if(!pt(b,&D1)) return 0; setcsr(ROUND_UP); r=crfun(kind,nn,q,b,&D1); setcsr(ROUND_NEAR); if(!(lo(r)>0)) continue;
    printf("bracket %s gamma=%g/%g mu=[%a,%a] ~ %.12f +- %s",kind?"abs":"crit",nn,q,a,b,x1,UP("%.1e",del));
    if(q>0){ I mm,w; setcsr(ROUND_UP); mm.n=-a; mm.h=b; w=om(mm,divi(mk(nn),mk(q))); setcsr(ROUND_NEAR); hx("omega",w); printf(" ~ [%s,%s]",DN("%.12f",-w.n),UP("%.12f",w.h)); }
    printf(" sign-=%s sign+=%s\n",UP("%.2e",l.h),DN("%.2e",lo(r))); fflush(stdout); return 1; }
  return 0; }

int main(int argc,char **argv){ static Cert C; setcsr(ROUND_NEAR);
  if(argc<2){ fprintf(stderr,"usage: qball_cert sweep a b | point mu1 ... | bracket n1/d1 ... (n/0 = infinity)\n"); return 1; }
  if(getenv("QDEBUG")) DEBUG=atoi(getenv("QDEBUG"));
  start0(&cur);
  if(!strcmp(argv[1],"sweep")){ double a=strtod(argv[2],0),b=strtod(argv[3],0),wd,x; int nb=0,cnt[3]={0,0,0}; char last='A'; double mA=1e9,mB=1e9,mC=1e9; double l1=1e9,l2=1e9,mK=0,mR=0; 
    if(!to(a)) return 2; x=a; { double e=0.75-a; wd=0.01*e*e; }
    while(x<b){ double y=x+wd,c,S; char w='-'; double m; int ok=0; I bm; if(y>b) y=b; c=0.5*(x+y); prv=cur; S=mx(y-c,c-x); 
      if(build(&cur,&prv,c,S)){ setcsr(ROUND_UP); S=mx(y-c,c-x); if(S>cur.S) cur.S=S; certify(&cur,1.0,0,&C); bm.n=-x; bm.h=y; if(!C.fail) ok=crit(bm,&C,&w,&m); setcsr(ROUND_NEAR); }
      if(!ok){ cur=prv; wd*=0.6; if(DEBUG)printf("shrink x=%.8f wd=%g fail=%d crit=%c\n",x,wd,C.fail,w); if(wd<1e-9){ printf("STUCK at %.17g\n",x); return 4; } continue; }
      nb++; cnt[w=='A'?0:w=='B'?1:2]++; if(w<last){ printf("ORDER VIOLATION\n"); return 5; } last=w;
      if(w=='A'&&m<mA)mA=m; if(w=='B'&&m<mB)mB=m; if(w=='C'&&m<mC)mC=m; if(C.lam1<l1)l1=C.lam1; if(C.lam2<l2)l2=C.lam2; if(C.K>mK)mK=C.K; if(C.rad>mR)mR=C.rad;
      printf("box %d [%a,%a] mu=%.8f %c margin=%s lam1=%s lam2=%s rho=%s K=%s rad=%s n=%d",nb,x,y,x,w,DN("%.4e",m),DN("%.3e",C.lam1),DN("%.4f",C.lam2),UP("%.2e",C.rho),UP("%.1f",C.K),UP("%.2e",C.rad),cur.n); hx("P",C.P); hx("P1",C.P1); printf("\n");
      x=y; wd*=1.25; if(wd>0.01) wd=0.01; }
    printf("SWEEP OK [%a,%a] boxes=%d A=%d B=%d C=%d minmargin A=%s B=%s C=%s lam1>=%s lam2>=%s maxK<=%s maxrad<=%s exact lam1=%a K=%a rad=%a\n",a,b,nb,cnt[0],cnt[1],cnt[2],DN("%.4e",mA),DN("%.4e",mB),DN("%.4e",mC),DN("%.4e",l1),DN("%.4f",l2),UP("%.1f",mK),UP("%.2e",mR),l1,mK,mR); }
  else if(!strcmp(argv[1],"point")){ int i; TAILH=1e-6; for(i=2;i<argc;i++){ double m=strtod(argv[i],0); if(!pt(m,&C)){ printf("point %a FAILED\n",m); return 4; }
      printf("point %a mu=%.10f lam1=%s lam2=%s rho=%s rad=%s",m,m,DN("%.3e",C.lam1),DN("%.4f",C.lam2),UP("%.2e",C.rho),UP("%.2e",C.rad)); hx("P",C.P);hx("P1",C.P1);hx("P2",C.P2);hx("B",C.B); printf(" ~ %.12f %.10f %.8f %.10f\n",C.P.h,C.P1.h,C.P2.h,C.B.h); } }
  else if(!strcmp(argv[1],"bracket")){ int i,k; TAILH=1e-6; for(k=0;k<2;k++) for(i=2;i<argc;i++){ double nn=0,q=0; if(sscanf(argv[i],"%lf/%lf",&nn,&q)!=2) return 1;
      if(!bracket(k,nn,q)){ printf("BRACKET FAILED %s %s\n",k?"abs":"crit",argv[i]); return 4; } } printf("BRACKETS OK\n"); }
  return 0; }
