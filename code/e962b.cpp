// Second program for Erdos #962: exact gpf by repeated division (no logarithms), on a window [L,R).
// Prints count of NMAX-smooth x in the window and an order-dependent hash of (x, gpf(x)).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
typedef uint64_t u64;
int main(int c,char**v){u64 L=strtoull(v[1],0,10),R=strtoull(v[2],0,10);int N=atoi(v[3]); if(L==0)L=1; // x=0 has no gpf (and would loop forever)
  std::vector<int> pr; for(int i=2;i<=N;i++){bool ok=1;for(int j=2;j*j<=i;j++)if(i%j==0){ok=0;break;}if(ok)pr.push_back(i);}
  u64 cnt=0,h=1469598103934665603ULL; const u64 W=1<<20;
  std::vector<u64> cof(W); std::vector<int> g(W);
  for(u64 lo=L;lo<R;lo+=W){u64 n=(R-lo<W)?R-lo:W;
    for(u64 i=0;i<n;i++){cof[i]=lo+i;g[i]=1;}
    for(int p:pr){u64 s=(lo+p-1)/p*p; for(u64 x=s;x<lo+n;x+=p){u64 i=x-lo; while(cof[i]%p==0)cof[i]/=p; g[i]=p;}}
    for(u64 i=0;i<n;i++) if(cof[i]==1&&lo+i>0){cnt++; u64 x=lo+i; h=(h^(x*4096+g[i]))*1099511628211ULL;}
  }
  printf("%lu %lu %lu %lu\n",L,R,cnt,h);}
