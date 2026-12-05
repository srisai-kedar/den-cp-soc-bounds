/* Per-sample cost of the DEN-CP online part: envelope update + interval, vs. a 3-state EKF step. */
#include <stdio.h>
#include <time.h>
#include <math.h>
static const float EDG[10]={0,.05f,.1f,.2f,.3f,.7f,.8f,.9f,.95f,1.0001f};
static const float SIG[9]={.068f,.0096f,.0048f,.0049f,.0052f,.0061f,.0041f,.0048f,.0209f};
static inline float sigm(float s){int i=0; while(i<8 && s>=EDG[i+1]) i++; return SIG[i];}
int main(){
  const long N=100000000; volatile float sink=0; float z=0,s=.5f,KH=.01f,K=.002f,I=-.5f,q=1.7f,c0=.005f;
  const float a=1.0f/(3600.f*1.035f), B=.025f, G=.04f;
  clock_t t0=clock();
  for(long k=0;k<N;k++){ float c=1.f-KH; c=c<0?0:(c>1?1:c);
    z = c*z + (B+G*fabsf(I))*a + K*sigm(s);
    float w=q*(c0+z); sink+= (s-w)+(s+w); s+=1e-9f; I=-I; }
  double tz=(double)(clock()-t0)/CLOCKS_PER_SEC/N*1e9;
  /* 3-state EKF step (predict + scalar update), no lookup tables */
  float x[3]={.5f,0,0},P[9]={1e-4f,0,0,0,1e-4f,0,0,0,1e-4f}; const float a1=.9f,a2=.99f,r=.0256f;
  t0=clock();
  for(long k=0;k<N/10;k++){ x[0]+=I*a; x[1]=a1*x[1]+.01f*I; x[2]=a2*x[2]+.001f*I;
    float F[3]={1,a1,a2}; for(int i=0;i<3;i++)for(int j=0;j<3;j++)P[3*i+j]*=F[i]*F[j]; P[0]+=1e-7f;P[4]+=1e-7f;P[8]+=1e-7f;
    float H[3]={.1f,1,1},PH[3],S=r; for(int i=0;i<3;i++){PH[i]=P[3*i]*H[0]+P[3*i+1]*H[1]+P[3*i+2]*H[2];S+=H[i]*PH[i];}
    float y=3.3f-(3.3f+.1f*(x[0]-.5f)+x[1]+x[2]); for(int i=0;i<3;i++){float Ki=PH[i]/S;x[i]+=Ki*y;}
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)P[3*i+j]-=PH[i]*PH[j]/S; sink+=x[0]; I=-I; }
  double te=(double)(clock()-t0)/CLOCKS_PER_SEC/(N/10)*1e9;
  printf("DEN-CP online part: %.2f ns/sample; 3-state EKF step: %.2f ns/sample; ratio %.1f%%\n",tz,te,100*tz/te);
  printf("memory: %zu bytes (model-error map 9+10 floats + quantile table 6 floats + state)\n",(9+10+6+1)*sizeof(float));
  return (int)sink&0;
}
