#!/usr/bin/env python3
"""Checks the upper-bound half of each claimed a(n) of A327909 independently:
every x in [a, a+n-1] has a prime factor > n (all primes <= n divided out leaves a cofactor > 1),
and a-1 is n-smooth (so the run cannot start earlier at the same place). Plain trial division."""
import sys
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
P=primes(2200)
def cof(x,n):
    for p in P:
        if p>n: break
        while x%p==0: x//=p
    return x
lo=int(sys.argv[2]) if len(sys.argv)>2 else 2
bad=0;cnt=0
for line in open(sys.argv[1]):
    n,a=line.split()
    if a.startswith('>'): continue
    n=int(n);a=int(a)
    if n<lo: continue
    cnt+=1
    ok=all(cof(x,n)>1 for x in range(a,a+n)) and cof(a-1,n)==1
    if not ok: bad+=1; print('FAIL',n,a)
print('checked',cnt,'failures',bad)
