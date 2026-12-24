// Brute force straight from the definition: candidate x > a_i is rejected iff some block
// a_j..a_m (j<m<=i) of consecutive earlier terms sums to x (two-pointer over positive terms).
#include <stdio.h>
#include <stdlib.h>
int main(int argc,char**argv){
  long N=atol(argv[1]); long *a=malloc(sizeof(long)*(N+2)); long n=0;
  a[n++]=1; printf("1\n");
  for(long x=2;x<=N;x++){
    int found=0; long s=0; long j=0;
    for(long m=0;m<n && !found;m++){ s+=a[m]; while(s>x){s-=a[j];j++;} if(s==x && m>j) found=1; }
    if(!found){ a[n++]=x; printf("%ld\n",x);} }
  return 0; }
