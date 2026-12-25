// Further detectors of Table II: slope windows, tuned adaptive charts, likelihood ratio (last 200 points), trend scan. ./further null <runs> <seed> 0 ; ./further delay <runs> <seed> <q> < thresholds
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static unsigned long long s[2];static double U(){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return ((s[1]+b>>11)+.5)/9007199254740992.0;}
static double G(){return sqrt(-2*log(U()))*cos(6.283185307179586*U());}
#define W 200
static const int LF[]={30,40,50,60,70,80,100};           // 0-6 single-window trend
static const int EN[]={20,30,40,60,100}; static const int EM[]={7,15,25,35}; // 7-26 ewma(1/N) lag m minus mean last m
// 27: isotonic distance on last W; 28 trend scan L=3..512
#define ND 29
int main(int c,char**v){int nul=!strcmp(v[1],"null"),runs=atoi(v[2]);s[0]=atoi(v[3])*7919ULL+1;s[1]=88172645463325252ULL;for(int i=0;i<50;i++)U();
 double q=atof(v[4]),w=nul?0:sqrt(6*log(1e4)/64000)/(q-sqrt(q));int H=1024,N=nul?H+20000:H+400;double thr[ND];if(!nul)for(int d=0;d<ND;d++)scanf("%lf",thr+d);
 double*z=malloc(8*N),*A=malloc(8*N+8),*B=malloc(8*N+8);double sm[ND]={0},sq[ND]={0};
 for(int r=0;r<runs;r++){A[0]=B[0]=0;double R[5]={0};static double Rh[5][40];for(int t=0;t<N;t++){int u=t-(H-1);z[t]=G()+(u<=0?w*u:-(q-1)*w*u);A[t+1]=A[t]+z[t];B[t+1]=B[t]+z[t]*t;}
  for(int k=0;k<5;k++)R[k]=z[0]; double mx[ND];int hit[ND]={0};for(int d=0;d<ND;d++)mx[d]=-1e9;
  for(int e=0;e<N;e++){ for(int k=0;k<5;k++){if(e)R[k]+=(z[e]-R[k])/EN[k];Rh[k][e%40]=R[k];} if(e<H)continue; double o[ND];
   for(int i=0;i<7;i++){int L=LF[i];double cc=e-(L-1)/2.;o[i]=-((B[e+1]-B[e+1-L])-cc*(A[e+1]-A[e+1-L]))/sqrt(L*((double)L*L-1)/12);}
   for(int k=0;k<5;k++)for(int m=0;m<4;m++)o[7+4*k+m]=Rh[k][(e-EM[m])%40]-(A[e+1]-A[e+1-EM[m]])/EM[m];
   o[28]=-1e9;for(int L=3;L<=512;L++){double cc=e-(L-1)/2.;double x=-((B[e+1]-B[e+1-L])-cc*(A[e+1]-A[e+1-L]))/sqrt(L*((double)L*L-1)/12);if(x>o[28])o[28]=x;}
   {static double S[W+1],M[W+1];int n=0;double ss=0,f=0;for(int t=e-W+1;t<=e;t++){double a=z[t],b=1;ss+=a*a;while(n&&S[n-1]*b>=a*M[n-1]){a+=S[n-1];b+=M[n-1];n--;}S[n]=a;M[n++]=b;}
    for(int i=0;i<n;i++)f+=S[i]*S[i]/M[i];
    /* GLR on suffix: max over start is monotone; variance-normalised by window */ o[27]=ss-f;}
   if(nul){for(int d=0;d<ND;d++)if(o[d]>mx[d])mx[d]=o[d];}else{int all=1;for(int d=0;d<ND;d++){if(!hit[d]&&o[d]>thr[d])hit[d]=e-H+1;if(!hit[d])all=0;}if(all)break;}}
  if(nul){for(int d=0;d<ND;d++)printf("%.5f ",mx[d]);puts("");}else for(int d=0;d<ND;d++){double h=hit[d]?hit[d]:400;sm[d]+=h;sq[d]+=h*h;}}
 if(!nul){for(int d=0;d<ND;d++)printf("%.2f(%.2f) ",sm[d]/runs,sqrt((sq[d]/runs-sm[d]*sm[d]/runs/runs)/runs));puts("");}}
