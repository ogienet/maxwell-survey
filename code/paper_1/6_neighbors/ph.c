// ph.c - forced photometry on Roman L2 frames.  gcc -O3 -march=native -ffast-math -fno-finite-math-only -shared -fPIC -o code/ph.so code/ph.c -lm
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <immintrin.h>
#define NX 4088
static int cmpf(const void*a,const void*b){float x=*(float*)a,y=*(float*)b;return (x>y)-(x<y);}
// decode one asdf-lz4 block body: sequence of [4B BE length][4B LE usize][lz4 block]; all sizes known. returns bytes written
int64_t unlz4(const uint8_t*in,int64_t nin,uint8_t*out,int64_t nout){
  int64_t q=0,w=0;
  while(q+8<=nin){
    int64_t L=((int64_t)in[q]<<24)|(in[q+1]<<16)|(in[q+2]<<8)|in[q+3]; const uint8_t*p=in+q+8,*e=in+q+4+L; uint8_t*o0=out+w,*o=o0;
    if(e>in+nin) return -1;
    while(p<e){
      unsigned t=*p++; int64_t l=t>>4; if(l==15){unsigned c;do{c=*p++;l+=c;}while(c==255);}
      if(o+l>out+nout) return -2; memcpy(o,p,l); p+=l;o+=l; if(p>=e)break;
      int64_t off=p[0]|(p[1]<<8); p+=2; int64_t m=t&15; if(m==15){unsigned c;do{c=*p++;m+=c;}while(c==255);} m+=4;
      if(o-off<out||o+m>out+nout) return -3;
      const uint8_t*s=o-off; if(off>=16&&0){} 
      if(off>=m){memcpy(o,s,m);o+=m;} else if(off==1){memset(o,*s,m);o+=m;} else for(int64_t i=0;i<m;i++)*o++=*s++;
    }
    w+=o-o0; q+=4+L;
  }
  return w;
}
// sum image: s = data + dumo(float16)
void addf16(const float*d,const uint16_t*h,float*s,int64_t n){ int64_t i=0; for(;i+8<=n;i+=8){ __m256 a=_mm256_loadu_ps(d+i),b=_mm256_cvtph_ps(_mm_loadu_si128((const __m128i*)(h+i))); _mm256_storeu_ps(s+i,_mm256_add_ps(a,b)); } for(;i<n;i++) s[i]=d[i]+_cvtsh_ss(h[i]); }

// combined slope image: uniform slope (data+dumo) where no resultant is saturated, fitted slope (data) elsewhere
void comb(const float*d,const uint16_t*h,const uint32_t*q,float*s,int64_t n){ int64_t i=0; const __m256i two=_mm256_set1_epi32(2); for(;i+8<=n;i+=8){ __m256 a=_mm256_loadu_ps(d+i),b=_mm256_cvtph_ps(_mm_loadu_si128((const __m128i*)(h+i))); __m256i m=_mm256_cmpeq_epi32(_mm256_and_si256(_mm256_loadu_si256((const __m256i*)(q+i)),two),two); __m256 c=_mm256_add_ps(a,b); __m256 ok=_mm256_cmp_ps(c,c,_CMP_ORD_Q); m=_mm256_or_si256(m,_mm256_xor_si256(_mm256_castps_si256(ok),_mm256_set1_epi32(-1))); _mm256_storeu_ps(s+i,_mm256_blendv_ps(c,a,_mm256_castsi256_ps(m))); } for(;i<n;i++){ float c=d[i]+_cvtsh_ss(h[i]); s[i]=((q[i]&2)||!(c==c))?d[i]:c; } }
static float kth(float*a,int n,int k){ int l=0,r=n-1; while(l<r){ float x=a[k]; int i=l,j=r; do{ while(a[i]<x)i++; while(x<a[j])j--; if(i<=j){float t=a[i];a[i]=a[j];a[j]=t;i++;j--;} }while(i<=j); if(j<k)l=i; if(k<i)r=j; } return a[k]; }
// channels per star: nr hard apertures (linear-edge), ng soft (gaussian) apertures. out: [n][nch] sky-subtracted sums; aux: [n][6] sky, nbad within r3, bad gaussian weight, jump-flagged pixels in r2.2, centroid dx,dy
void phot(const float*im,const uint32_t*dq,int n,const double*x,const double*y,int nr,const float*R,int ng,const float*sg,float*out,float*aux){
  int nc=nr+ng; enum{H=6,W=13};
  static int au[700],av[700],na=0; if(!na){ for(int v=-12;v<=12;v++)for(int u=-12;u<=12;u++){int r2=u*u+v*v; if(r2>=49&&r2<=150&&((u+v)&1)==0){au[na]=u;av[na]=v;na++;}} }
  for(int i=0;i<n;i++){
    float*o=out+(int64_t)i*nc,*a=aux+(int64_t)i*6; for(int k=0;k<nc;k++)o[k]=NAN; for(int k=0;k<6;k++)a[k]=NAN;
    double X=x[i],Y=y[i]; if(!(X>13&&Y>13&&X<NX-14&&Y<NX-14))continue; int ix=(int)lround(X),iy=(int)lround(Y);
    float sk[700]; int ns=0; for(int k=0;k<na;k++){ int64_t p=(int64_t)(iy+av[k])*NX+ix+au[k]; float f=im[p]; if((dq[p]&1)||!isfinite(f))continue; sk[ns++]=f; }
    if(ns<40)continue; int c0=(int)(ns*0.08f),c1=(int)(ns*0.50f); kth(sk,ns,c1); kth(sk,c1,c0); double ss=0; for(int k=c0;k<c1;k++)ss+=sk[k]; float sky=ss/(c1-c0);
    float dx[W],dy[W],gx[8][W],gy[8][W],cx[W],cy[W]; for(int u=0;u<W;u++){ dx[u]=ix+u-H-X; dy[u]=iy+u-H-Y; for(int k=0;k<ng;k++){ float q=1/(2*sg[k]*sg[k]); gx[k][u]=expf(-dx[u]*dx[u]*q); gy[k][u]=expf(-dy[u]*dy[u]*q);} cx[u]=expf(-dx[u]*dx[u]/2.88f); cy[u]=expf(-dy[u]*dy[u]/2.88f); }
    float S[16]={0}; float nb=0,wb=0,wt=0,jp=0; double mx=0,my=0,mw=0; 
    for(int v=0;v<W;v++){ const float*r0=im+(int64_t)(iy+v-H)*NX+ix-H; const uint32_t*q0=dq+(int64_t)(iy+v-H)*NX+ix-H; float f[W],rr[W],s=0;
      for(int u=0;u<W;u++){ int b=(q0[u]&1)||!isfinite(r0[u]); f[u]=b?0:r0[u]-sky; float r2=dx[u]*dx[u]+dy[v]*dy[v]; rr[u]=r2; float g=cx[u]*cy[v]; wt+=g; if(b){ wb+=g; if(r2<=9)nb+=1; } if(r2<=4.84f&&(q0[u]&4))jp+=1; if(r2<9){float w=g*f[u];mx+=w*dx[u];my+=w*dy[v];mw+=w;} }
      for(int k=0;k<nr;k++){ s=0; for(int u=0;u<W;u++){ float w=R[k]+0.5f-sqrtf(rr[u]); w=w<0?0:(w>1?1:w); s+=w*f[u]; } S[k]+=s; }
      for(int k=0;k<ng;k++){ s=0; for(int u=0;u<W;u++) s+=gx[k][u]*f[u]; S[nr+k]+=s*gy[k][v]; } }
    for(int k=0;k<nc;k++)o[k]=S[k]; a[0]=sky;a[1]=nb;a[2]=wb/wt;a[3]=jp;a[4]=mw>0?mx/mw:NAN;a[5]=mw>0?my/mw:NAN;
  }
}
