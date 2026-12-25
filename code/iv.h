/* iv.h : binary64 interval arithmetic with the MXCSR rounding mode set to
   "up"; a lower end l is stored as -l, so one mode serves both ends.
   The square root is a software iteration with a verified final test.      */
#ifndef IV_H
#define IV_H
/* ------------------------------------------------------------ rounding --- */
static void setcsr(unsigned v){ __asm__ __volatile__("ldmxcsr %0"::"m"(v):"memory"); }
#define ROUND_NEAR 0x1F80u
#define ROUND_UP   0x5F80u

typedef struct { double n, h; } I;       /* n = -lower, h = upper */
static inline double mx(double a,double b){ return a>b?a:b; }
static inline I mk(double a){ I r; r.n=-a; r.h=a; return r; }
static inline I add(I a,I b){ I r; r.n=a.n+b.n; r.h=a.h+b.h; return r; }
static inline I neg(I a){ I r; r.n=a.h; r.h=a.n; return r; }
static inline I sub(I a,I b){ return add(a,neg(b)); }
static inline I mul(I a,I b){
  double al=-a.n, ah2=-a.h, bl=-b.n;
  I r;
  r.h=mx(mx(a.n*b.n,a.h*b.h),mx(al*b.h,a.h*bl));
  r.n=mx(mx(a.n*b.h,a.h*b.n),mx(al*b.n,ah2*b.h));
  return r; }
static inline I scl(I a,double s){ I r; r.n=a.n*s; r.h=a.h*s; return r; } /* s>=0 */
static inline double mag(I a){ return mx(a.n,a.h); }                      /* upper bound of |a| */
static inline double lo(I a){ return -a.n; }
static inline I hull0(double m){ I r; r.n=m; r.h=m; return r; }          /* [-m,m] */
static I inv(I a){ I r; if(!(lo(a)>0)){ fprintf(stderr,"inv: nonpositive\n"); exit(3);} 
  r.h=1.0/lo(a); r.n=(-1.0)/a.h; return r; }                             /* a>0 */
static I divi(I a,I b){ return mul(a,inv(b)); }
/* lower bound of x*y for doubles x,y>=0 in round-up mode */
static inline double mlo(double x,double y){ return -((-x)*y); }
static double sqrtf64(double x){ double s=x>1?x:1; int i; if(x<=0) return 0; 
  for(i=0;i<1100;i++){ double t=0.5*(s+x/s); if(t>=s) break; s=t; } return s; }
static double sq_up(double x){ double s=sqrtf64(x); if(x<=0) return 0; while(!(mlo(s,s)>=x)) s=s*1.0000000000000004; return s; }
static double sq_lo(double x){ double s=sqrtf64(x); if(x<=0) return 0; while(!(s*s<=x)) s=-((-s)*0.9999999999999996); return s; }

/* ------------------------------------------------- outward decimals ------ */
/* glibc printf and strtod do not follow a rounding mode that is set only in
   MXCSR, so a printed bound has to be checked: print, read back, and step
   outward until the text is strictly below (up=0) or above (up=1) the value.
   strtod is monotone, so strtod(text)<x proves text<x.  No libm is used.    */
static const char *dirfmt(const char *fmt,double x,int up){
  static char ring[16][64]; static unsigned at; char *b=ring[at++&15];
  double y=x,step=(x<0?-x:x)*0x1p-40; if(!(step>0)) step=1e-300;
  for(;;){ double t; snprintf(b,64,fmt,y); t=strtod(b,0); if(up?t>x:t<x) return b;
    y=up?y+step:y-step; step+=step; } }
#define DN(f,x) dirfmt(f,x,0)
#define UP(f,x) dirfmt(f,x,1)

#endif
