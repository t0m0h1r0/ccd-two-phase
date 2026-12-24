#include <stdint.h>
#include <stdlib.h>
typedef uint64_t u; 
static u pw(u a,u e,u p){u r=1;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
/* row echelon on first k columns of n x m (values < p < 2^31), returns rank */
long elim(int64_t*M,long n,long m,long k,u p){
 long r=0; int64_t*t=malloc(m*8); double ip=1.0/(double)p;
 for(long c=0;c<k&&r<n;c++){ long q=r; while(q<n&&!M[q*m+c])q++; if(q==n)continue;
  int64_t*R=M+r*m; if(q!=r){int64_t*Q=M+q*m; for(long j=0;j<m;j++){int64_t x=R[j];R[j]=Q[j];Q[j]=x;}}
  u iv=pw(R[c],p-2,p); for(long j=c;j<m;j++)R[j]=(u)R[j]*iv%p;
  for(long i=q+1>r+1?r+1:r+1;i<n;i++){int64_t*A=M+i*m; int64_t f=A[c]; if(!f)continue; f=p-f;
   for(long j=c;j<m;j++){ int64_t v=A[j]+f*R[j]; int64_t w=v-(int64_t)((double)v*ip)*(int64_t)p; w+=(w>>63)&p; w-=((int64_t)p-1-w)>>63&p; A[j]=w; } }
  r++; } free(t); return r; }
