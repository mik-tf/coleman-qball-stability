/* thinwall_cert.c : validated bounds near the thin wall end mu -> 3/4.
   Write eps = 3/4 - mu in (0,EPS0], EPS0 = 0.019, and let g solve
     Lap g = W'(g),  2W = u ((3/2-u)^2/3 - eps),  u = g^2.
   Part 1: positive supersolutions phi = F(g(r)) with L phi >= LAM phi outside
           and inside the sphere u = UD, for every energy value E in [0,E0].
   Part 2: lower bound of 2 eps N'/N, uniform on each eps cell; must exceed 1.
   No libm, no FMA, no sqrt instruction, no x87.                             */
#include <stdio.h>
#include <stdlib.h>
#include "iv.h"

static I iv(double a,double b){ I r; r.n=-a; r.h=b; return r; }
static I rat(int p,int q){ return divi(mk((double)(p<0?-p:p)),mk((double)q)); }

#define LAMN 9                      /* LAM = 9/20 */
#define LAMD 20

/* G = g^{2-a}(L phi - LAM phi) for phi = g^a p(u), p polynomial in x = u-c;
   if odiv, E = 0 and the common factor u is divided out                      */
static I G(I u,I eps,I E,int an,int ad,const int*cf,int n,int c,int odiv){
  I x=sub(u,mk((double)c)),p=mk(0),dp=mk(0),ddp=mk(0),a=rat(an,ad),W2,w1,w2,mu,t,s; int k;
  for(k=n-1;k>=0;k--){ ddp=add(mul(ddp,x),scl(dp,2)); dp=add(mul(dp,x),p); p=add(mul(p,x),mk((double)cf[k])); }
  mu=sub(mk(0.75),eps);
  t=sub(u,mk(1.5)); W2=sub(mul(mul(t,t),rat(1,3)),eps);              /* 2W/u */
  w1=add(mu,mul(u,sub(u,mk(2)))); w2=add(mu,mul(u,sub(scl(u,5),mk(6))));
  s=add(mul(mul(a,sub(a,mk(1))),p),add(mul(mul(add(scl(a,4),mk(2)),u),dp),mul(scl(mul(u,u),4),ddp)));
  t=add(mul(a,p),scl(mul(u,dp),2));
  { I r=sub(mul(sub(w2,rat(LAMN,LAMD)),p),mul(w1,t));
    r=sub(r,mul(W2,s));
    if(odiv) return r;
    return sub(mul(u,r),mul(scl(E,2),s)); }
}
static double polylo(I u,const int*cf,int n,int c){ I x=sub(u,mk((double)c)),p=mk(0); int k;
  for(k=n-1;k>=0;k--) p=add(mul(p,x),mk((double)cf[k])); return lo(p); }

static int super(double eps0){
  /* G is affine in eps and in E separately: the four corners suffice */
  static const int out[3]={58,-60,-41}, in[3]={50,60,-60};
  double UD=0.65625,E0=(1.5+eps0)*(eps0/2),m=1e9,mp=1e9; int i,e,k,ok=1;
  double top=1.5+eps0;
  for(e=0;e<2;e++) for(k=0;k<2;k++){ I u,g; double v,b;
    for(i=0;i<21504;i++){                  /* 21504/32768 = UD, exact dyadic nodes */
      u=iv((double)i/32768.0,(double)(i+1)/32768.0);
      g=G(u,mk(e?eps0:0.0),mk(k?E0:0.0),1,2,out,3,0,!k); v=lo(g); if(v<m) m=v; if(!(v>0)) ok=0;
      v=polylo(u,out,3,0); if(v<mp) mp=v; if(!(v>0)) ok=0; }
    for(i=0;(b=UD+(double)i/16384.0)<top;i++){
      u=iv(b,b+1.0/16384.0);
      g=G(u,mk(e?eps0:0.0),mk(k?E0:0.0),0,1,in,3,1,0); v=lo(g); if(v<m) m=v; if(!(v>0)) ok=0;
      v=polylo(u,in,3,1); if(v<mp) mp=v; if(!(v>0)) ok=0; } }
  printf("super: LAM=%d/%d UD=%.5f min(G)>=%s [%a] min(p)>=%s %s\n",LAMN,LAMD,UD,DN("%.6f",m),m,DN("%.6f",mp),ok?"OK":"FAIL");
  return ok; }

static I third; 
static I rt(double s,double e){ /* sqrt((3/2-s)^2/3 - e) */
  I t=mk(0),q,r; t.h=1.5-s; t.n=s-1.5; q=sub(mul(mul(t,t),third),mk(e)); 
  r.h=sq_up(q.h); r.n=-sq_lo(lo(q)); return r; }

#define NC 512                      /* cells per unit of u: exact nodes */
static int cell(double ea,double eb,double*mn){
  const int ks=(int)(1.09375*NC),kp=NC/8;         /* s_* = 1.09375, s' = 1/8 */
  static double Dv[2*NC]; double hh=1.0/NC,s,sg=0,sgT=0,e0r=(1.5+eb)*0.5,E0=e0r*eb,Y,Dp,Q,A,b,sup,tau,M,gb,k,x,main,val; int i;
  (void)ea;
  /* sigma_{s'} >= 1/2 int_{s'}^{3/2-sqrt(3eps)} : lower Riemann sums, integrand decreasing in s and eps */
  for(i=0;i<3*NC/2;i++){ double v=lo(rt((i+1)*hh,eb)); if(v<0) v=0; v=mlo(0.5*hh,v); 
    sgT=-((-sgT)-v); if(i>=kp) sg=-((-sg)-v); }
  /* D(s) = int_s^{s*} dv/(2 v sqrt(..)) : upper sums */
  Dv[ks]=0;
  for(i=ks-1;i>=kp;i--){ double q=lo(rt((i+1)*hh,eb)); if(!(q>0)) return 0; Dv[i]=Dv[i+1]+hh/mlo(2*(i*hh),q); }
  Dp=Dv[kp];
  Y=-((-mlo(2,sg))/e0r); Y=-(eb*Dp-Y);            /* eps R(s*) >= Y */
  if(!(Y>0)) return 0;
  Q=(1.5+eb)-ks*hh;
  for(i=kp;i<ks;i++){ double z=1+eb*Dv[i]/Y; Q+=hh*(z*z*z); }
  { double z=1+eb*Dp/Y; b=eb/mlo(mlo(2,lo(rt(kp*hh,eb))),Y); Q+=(kp*hh)*(z*z*z+3*z*z*b+6*z*b*b+6*b*b*b); }
  A=mlo(mlo(0.75,mlo(ks*hh,ks*hh)),Y); A=-((-A)/Q);   /* eps J1^2/J2 >= A */
  /* sigma <= int_0^{g0} sqrt(2W+2E0) dg, cells 1/1024 in g, g0 <= sqrt(3/2+eps) */
  sup=0; { double g0=sq_up(1.5+eb); for(i=0;i/1024.0<g0;i++){ I g=iv(i/1024.0,(i+1)/1024.0),u=mul(g,g),t=sub(mk(1.5),u),q;
      q=mul(u,sub(mul(mul(t,t),third),mk(ea))); s=q.h; if(s<0) s=0; sup+=sq_up(s+2*E0)/1024.0; } }
  /* tau <= M^2/9 + E0/2, M >= |W'| on u in [1.1,3/2+eps] ; bootstrap on r <= 1 */
  { double m1=0.25+eb, m2=(0.5+eb)*(0.5+eb)-mlo(1,0.25)-ea; if(m2>m1) m1=m2; M=sq_up(1.5+eb)*m1; }
  gb=sq_lo(-(sq_up(3*eb)-1.5)); gb=-(M/6-gb); if(!(gb>0)) return 0; if(!(mlo(gb,gb)>1.1)) return 0;
  tau=M*M/9+E0/2;
  /* 2 eps N'/N >= 2 A x (1 - k x) - 4 eps/LAM , x = 1/sigma, k = 2 tau/LAM */
  k=2*tau*LAMD/LAMN; if(!(2*k<sgT)) return 0;       /* monotone in x up to 1/(2k) */
  x=-((-1.0)/sup); main=mlo(mlo(2*A,x),-(k*(1/sup)-1));
  val=-((4*eb*LAMD)/LAMN-main);
  printf("cell [%a,%a] epsR>=%s A>=%s sigma in [%s,%s] tau<=%s  2epsN'/N>=%s [%a]\n",ea,eb,DN("%.5f",Y),DN("%.5f",A),DN("%.5f",sgT),UP("%.5f",sup),UP("%.5f",tau),DN("%.5f",val),val);
  if(val<*mn) *mn=val; return val>1; }

/* eps0 is the double just above 0.019 (the literal 0.019 rounds below it) */
int main(void){ double eps0=0x1.374bc6a7ef9dcp-6,mn=1e9; int i,n=19,ok;
  setcsr(ROUND_UP); third=divi(mk(1),mk(3));
  ok=super(eps0);
  for(i=0;i<n;i++){ double a=i?mlo(0.001,(double)i):0.0,b=0.001*(i+1); if(i==n-1&&b<eps0) b=eps0; if(!cell(a,b,&mn)) { ok=0; printf("cell %d FAIL\n",i);} }
  printf("THINWALL %s eps in (0,%a] min 2epsN'/N>=%s [%a]\n",ok?"OK":"FAIL",eps0,DN("%.5f",mn),mn);
  return !ok; }
