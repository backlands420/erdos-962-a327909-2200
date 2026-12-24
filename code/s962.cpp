// Erdos #962 / OEIS A327909: a(n) = smallest start of a run of >= n consecutive integers each having a prime factor > n.
// Barriers for n are the n-smooth integers (largest prime factor gpf <= n).  We list, in increasing order, every
// integer x in [1,X) that is NMAX-smooth together with gpf(x), and feed them to an exact step-function scan.
// Smoothness: segmented log sieve, u16 fixed point (256 per bit).  Prime powers p^k | x add round(256 log2 p) each.
// A smooth x gets exactly sum = 256 log2 x up to rounding (<= 41 terms * 0.5/256 bit); a non-smooth x misses at least
// log2(NMAX+1) > 10 bits. Threshold 256*(log2 lo - 5).  The small-prime part (p <= 13, p^k <= MOD powers) comes from a
// precomputed periodic pattern; higher powers and primes 17..NMAX are sieved.  gpf: last prime >= 17 written in gp[];
// if none, gpf is found by trial division by 2..13.  Integers below 2^24 are handled by exact trial division.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
#include <chrono>
typedef uint64_t u64; typedef uint16_t u16; typedef uint32_t u32;
static int NMAX; static std::vector<int> pr; static std::vector<u16> lgp;
static const u64 MOD=32ULL*27*25*7*11*13;   // pattern period: 2^5 3^3 5^2 7 11 13
static std::vector<u16> pat;
static const u64 S=1<<17;                    // segment length
struct Pt{u64 v; u64 x()const{return v>>12;} int g()const{return v&4095;}};
static u64 X0,X1; static const u64 BLK=1ULL<<27; static std::atomic<u64> nb;
static std::vector<std::vector<Pt>> res; static std::vector<std::atomic<int>>* ready; static std::atomic<u64> scanned{0};
static int gpf_small(u64 x){int g=1;for(int p:pr){if((u64)p*p>x)break; if(x%p==0){g=p;while(x%p==0)x/=p;}} if(x>1)g=(int)std::max<u64>(g,x); return g;}
static void work(){
  std::vector<u16> lg(S),gp(S);
  for(;;){u64 b=nb++; u64 blo=X0+b*BLK; if(blo>=X1)return; u64 bhi=std::min(X1,blo+BLK);
    while(b>scanned.load()+12) std::this_thread::sleep_for(std::chrono::milliseconds(50));
    std::vector<Pt>&out=res[b];
    for(u64 lo=blo;lo<bhi;lo+=S){u64 n=std::min(S,bhi-lo);
      if(lo<(1ULL<<24)){for(u64 x=std::max<u64>(lo,1);x<lo+n;x++){int g=gpf_small(x);if(g<=NMAX)out.push_back({(x<<12)|(u64)g});}continue;}
      // pattern
      u64 off=lo%MOD; u64 done=0; while(done<n){u64 c=std::min(n-done,MOD-off);memcpy(&lg[done],&pat[off],c*2);done+=c;off=0;}
      memset(gp.data(),0,n*2);
      for(size_t i=0;i<pr.size();i++){int p=pr[i];u16 l=lgp[i];
        u64 q=p; int k=1;
        if(p<=13){ // powers beyond those in MOD
          int e=(p==2?5:p==3?3:p==5?2:1); for(int t=0;t<e;t++)q*=p; k=e+1;}
        for(;q<lo+n;q*=p,k++){u64 s=(lo+q-1)/q*q; if(p>13&&k==1){for(u64 x=s-lo;x<n;x+=q){lg[x]+=l;gp[x]=p;}} else {for(u64 x=s-lo;x<n;x+=q)lg[x]+=l;}
          if(q>(lo+n)/p)break;}
      }
      int thr=(int)floor(256.0*(log2((double)lo)-5.0));
      for(u64 i=0;i<n;i++) if(lg[i]>=thr){u64 x=lo+i;int g=gp[i]; if(!g){g=1;u64 y=x;for(int p:{2,3,5,7,11,13})if(y%p==0){g=p;while(y%p==0)y/=p;} if(y!=1){fprintf(stderr,"BAD smooth %lu\n",x);exit(1);}}
        out.push_back({(x<<12)|(u64)g});}
    }
    (*ready)[b].store(1);}}
int main(int c,char**v){X1=strtoull(v[1],0,10);NMAX=atoi(v[2]);int T=atoi(v[3]);X0=0;
  if(NMAX<40||NMAX>=4096){fprintf(stderr,"NMAX must be in [40,4095] (log threshold and 12-bit packing)\n");return 1;}
  for(int i=2;i<=NMAX;i++){bool ok=1;for(int j=2;j*j<=i;j++)if(i%j==0){ok=0;break;}if(ok)pr.push_back(i);}
  for(int p:pr)lgp.push_back((u16)lround(256.0*log2((double)p)));
  pat.assign(MOD,0); for(size_t i=0;i<pr.size()&&pr[i]<=13;i++){int p=pr[i];int e=(p==2?5:p==3?3:p==5?2:1);u64 q=1;for(int t=0;t<e;t++){q*=p;for(u64 x=0;x<MOD;x+=q)pat[x]+=lgp[i];}}
  u64 NB=(X1-X0+BLK-1)/BLK; res.resize(NB); ready=new std::vector<std::atomic<int>>(NB); for(auto&r:*ready)r.store(0);
  // scan: step function of last barrier, processed block by block as they complete (in order)
  std::vector<u64> a(NMAX+2,0); std::vector<int> nxt(NMAX+3); for(int i=0;i<=NMAX+2;i++)nxt[i]=i; // union-find next unfound
  auto find=[&](int i){int r=i;while(nxt[r]!=r)r=nxt[r];while(nxt[i]!=r){int t=nxt[i];nxt[i]=r;i=t;}return r;};
  struct Bk{int lo; u64 L;}; std::vector<Bk> st; st.push_back({1,0}); // block covers [lo, next.lo-1] (last covers to NMAX); x=0 acts as barrier
  std::vector<std::thread> th;for(int i=0;i<T;i++)th.emplace_back(work);
  u64 npts=0;
  for(u64 b=0;b<NB;b++){ while(!(*ready)[b].load()) std::this_thread::sleep_for(std::chrono::milliseconds(20));for(auto&P:res[b]){u64 x=P.x();int g=P.g();npts++;
      int hiN=NMAX;
      while(!st.empty()&&st.back().lo>=g){Bk B=st.back();st.pop_back();int lo2=B.lo;
        long long m=(long long)(x-B.L-1); int top=(int)std::min<long long>(hiN,m);
        for(int nn=find(lo2);nn<=top;nn=find(nn)){a[nn]=B.L+1;nxt[nn]=nn+1;}
        hiN=lo2-1;}
      if(!st.empty()&&hiN>=g){Bk&B=st.back(); long long m=(long long)(x-B.L-1); int top=(int)std::min<long long>(hiN,m);
        for(int nn=find(g);nn<=top;nn=find(nn)){a[nn]=B.L+1;nxt[nn]=nn+1;}}
      st.push_back({g,x});}
    std::vector<Pt>().swap(res[b]); scanned.store(b); if(b%512==0){fprintf(stderr,"block %lu x<%lu found_upto",b,X0+(b+1)*BLK); int f=0; for(int n=2;n<=NMAX;n++) if(a[n])f=n; fprintf(stderr," %d\n",f);} }
  for(auto&t:th)t.join();
  fprintf(stderr,"X=%lu NMAX=%d smooth=%lu\n",X1,NMAX,npts);
  for(int n=1;n<=NMAX;n++) if(a[n])printf("%d %lu\n",n,a[n]); else {printf("%d >%lu\n",n,X1);}
}
