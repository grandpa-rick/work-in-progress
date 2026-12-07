import sys
from common import *
def run(n,m,y):
    N=n+m; L=n-m+1; H=tuple(range(L+1,n+1))
    s=tuple(range(1,n+1))+(y,)+H
    fs,_=factors(n,m)
    z=apply({s:1},fs)
    u=H+(y,)+tuple(range(1,n+1))
    return z.get(u,0), len(z)
for n in range(3,8):
    for m in range(3,n+1):
        if n+m>12: continue
        L=n-m+1
        print(n,m,[run(n,m,y)[0] for y in range(L+1,n+1)],flush=True)
