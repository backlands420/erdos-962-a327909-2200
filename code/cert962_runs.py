import sys
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
P=primes(2300)
def cof(x,n):
    for p in P:
        if p>n: break
        while x%p==0: x//=p
    return x
R=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
# longest n per start
mx={}
for n,a in R: mx[a]=max(mx.get(a,0),n)
bad=0
for a,n in mx.items():
    L=0
    while cof(a+L,n)>1: L+=1          # run length of numbers with a prime factor > n starting at a
    ok = L>=n and cof(a-1,n)==1
    print('start',a,'largest n',n,'run length',L,'ok' if ok else 'FAIL'); bad+=not ok
for n,a in R:
    if cof(a-1,n)!=1: bad+=1; print('a-1 not smooth',n,a)
print('failures',bad)
