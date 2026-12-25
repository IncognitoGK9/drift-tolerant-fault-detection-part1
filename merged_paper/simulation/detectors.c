// Detectors of Table II (upper rows) and false alarms, in cone coordinates. ./detectors null <runs> <seed> <path c|r|s> <noise g|u|t|r|rs> <w> [shape] ; ./detectors delay <runs> <seed> <q> <5 thresholds>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define JM 256
static uint64_t s[4]; static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nx(){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static void seed(uint64_t z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t y=z;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s[i]=y^(y>>31);}}
static double U(){return ((nx()>>11)+0.5)*(1.0/9007199254740992.0);}
static double G(){static int h=0;static double g;if(h){h=0;return g;}double a=sqrt(-2*log(U())),b=2*M_PI*U();g=a*sin(b);h=1;return a*cos(b);}
typedef struct{int j,a;double kap,c,nv;} T; // block starts at e+a
static T tmpl(int j,double kap){int n=(int)(j*(sqrt(kap)+1)*2)+20;double sum=0,best=-1e300;int bs=0;
 for(int p=0,i=n-1;i>=0;i--,p++){double q=(i-n+1)+j;double m=q<=0?q:(1-kap)*q;sum+=m;double mu=sum/(p+1);if(mu>=best){best=mu;bs=i;}}
 T t;t.j=j;t.kap=kap;t.a=bs-n+1;t.c=best;double nv=0;for(int i=bs;i<n;i++){double q=(i-n+1)+j;double m=(q<=0?q:(1-kap)*q)-best;nv+=m*m;}t.nv=sqrt(nv);return t;}
static T fam[13][JM+1]; static int nk; // 0..11 grid, 12 oracle
static double *S0,*S1;
static inline double vstat(int e,const T*t){int lo=e+t->a;if(lo<0)return -1e300;int hi=e-t->j;double A0=S0[hi+1]-S0[lo],A1=S1[hi+1]-S1[lo],B0=S0[e+1]-S0[hi+1],B1=S1[e+1]-S1[hi+1];
 double o=t->j-e; // q = n + o
 return ((A1+(o-t->c)*A0)+(1-t->kap)*B1+((1-t->kap)*o-t->c)*B0)/t->nv;}
#define ND 5
static void stats(int e,double*out,double ew,double m7,int orc){for(int d=0;d<ND;d++)out[d]=-1e300;
 if(orc)for(int j=1;j<=JM&&j<=e;j++){double z=vstat(e,&fam[12][j]);if(z>out[0])out[0]=z;}
 for(int k=0;k<12;k++)for(int j=1;j<=JM&&j<=e;j++){double z=vstat(e,&fam[k][j]);if(z>out[1])out[1]=z;}
 for(int L=3;L<=2*JM&&L<=e+1;L++){double c=e-(L-1)/2.0;double z=-((S1[e+1]-S1[e+1-L])-c*(S0[e+1]-S0[e+1-L]))/sqrt(L*((double)L*L-1)/12.0);if(z>out[2])out[2]=z;}
 for(int L=1;L<=JM&&2*L<=e+1;L++){double z=(2*S0[e+1-L]-S0[e+1-2*L]-S0[e+1])/sqrt(2.0*L);if(z>out[3])out[3]=z;}
 out[4]=ew-m7;}
int main(int c,char**v){int runs=atoi(v[2]);seed(atoll(v[3]));for(int k=0;k<12;k++)for(int j=1;j<=JM;j++)fam[k][j]=tmpl(j,1.25*pow(1.26,k));
 int nul=!strcmp(v[1],"null");int H=1024;int N=nul?H+20000:H+400;S0=calloc(N+2,8);S1=calloc(N+2,8);double*z=malloc(8*N),*R=malloc(8*(N+1));
 const char*path=nul?v[4]:"";const char*noi=nul?v[5]:"g";double wn=nul?atof(v[6]):0;double qo=(nul&&c>7)?atof(v[7]):0;if(qo>0)for(int j=1;j<=JM;j++)fam[12][j]=tmpl(j,qo);
 double q=0,w=0,thr[ND];if(!nul){q=atof(v[4]);w=sqrt(6*log(1e4)/(40.*40*40))/(q-sqrt(q));for(int d=0;d<ND;d++)thr[d]=atof(v[5+d]);for(int j=1;j<=JM;j++)fam[12][j]=tmpl(j,q);}
 double sm[ND]={0},sq[ND]={0};int cens[ND]={0};
 for(int r=0;r<runs;r++){double ar=0,lev=0;int up=0;
  for(int t=0;t<N;t++){double e;if(noi[0]=='g')e=G();else if(noi[0]=='u')e=(U()-.5)*sqrt(12);else if(noi[0]=='t'){double g=G(),x=0;for(int i=0;i<5;i++){double a=G();x+=a*a;}e=g/sqrt(x/5)*sqrt(3./5);}
    else{ar=0.3*ar+sqrt(1-.09)*G();e=ar;if(noi[1]=='s')e/=sqrt(1.3/0.7);}
    double mu;if(nul){if(path[0]=='c')mu=0;else if(path[0]=='r')mu=wn*t;else{if(U()<1/40.)up=!up;lev+=up?wn:0;mu=lev;}}
    else{int u=t-(H-1);mu=u<=0?w*u:-(q-1)*w*u;}
    z[t]=e+mu;S0[t+1]=S0[t]+z[t];S1[t+1]=S1[t]+z[t]*t;}
  R[0]=z[0];for(int t=0;t<N;t++)R[t+1]=R[t]+(z[t]-R[t])/20.;
  double mx[ND];int hit[ND];for(int d=0;d<ND;d++){mx[d]=-1e300;hit[d]=0;}
  for(int e=H;e<N;e++){double o[ND];if(qo>0){o[1]=o[2]=o[3]=o[4]=-1e300;o[0]=-1e300;for(int j=1;j<=JM;j++){double x=vstat(e,&fam[12][j]);if(x>o[0])o[0]=x;}}else stats(e,o,R[e-6],(S0[e+1]-S0[e-6])/7,!nul);
   if(nul){for(int d=0;d<ND;d++)if(o[d]>mx[d])mx[d]=o[d];}
   else{int all=1;for(int d=0;d<ND;d++){if(!hit[d]&&o[d]>thr[d])hit[d]=e-H+1;if(!hit[d])all=0;}if(all||(hit[0]&&hit[1]&&hit[2]&&hit[3]&&e-H>399))break;}}
  if(nul&&qo>0)printf("%.5f\n",mx[0]);else if(nul)printf("%.5f %.5f %.5f %.5f\n",mx[1],mx[2],mx[3],mx[4]);
  else for(int d=0;d<ND;d++){int h=hit[d];if(!h){cens[d]++;h=400;}sm[d]+=h;sq[d]+=(double)h*h;}}
 if(!nul){printf("%g %.6f",q,w);for(int d=0;d<ND;d++){double m=sm[d]/runs;printf("  %.3f %.3f %.4f",m,sqrt((sq[d]/runs-m*m)/runs),(double)cens[d]/runs);}printf("\n");}
 return 0;}
