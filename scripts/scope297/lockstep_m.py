"""Exact check of general-m lockstep: orbit O of (s_y, s_y') under simultaneous moves;
pairs with first coord u_y must be exactly {(u_y,u_y')}, pairs with second coord u_y' exactly the same.
Also <z_y,u_y> = (-1)^{mL-1}."""
import sys
from common import *
def mv(w,i):
    return w[:i-1]+(w[i],w[i-1])+w[i+1:] if w[i-1]<w[i] else w
for n,m in [(3,3),(4,3),(4,4),(5,3),(5,4),(5,5),(6,3)]:
    N=n+m; L=n-m+1; H=tuple(range(L+1,n+1))
    fs,_=factors(n,m)
    for y in H:
        s=tuple(range(1,n+1))+(y,)+H; u=H+(y,)+tuple(range(1,n+1))
        z=apply({s:1},fs); cu=z.get(u,0)
        for yp in H:
            if yp==y: continue
            sp=tuple(range(1,n+1))+(yp,)+H; up=H+(yp,)+tuple(range(1,n+1))
            seen={(s,sp)}; st=[(s,sp)]
            while st:
                a,b=st.pop()
                for i in range(1,N):
                    p=(mv(a,i),mv(b,i))
                    if p not in seen: seen.add(p); st.append(p)
            f=[p for p in seen if p[0]==u]; g=[p for p in seen if p[1]==up]
            ok = f==[(u,up)] and g==[(u,up)] and cu==(-1)**(m*L-1)
            print(n,m,y,yp,len(seen),cu,ok,flush=True)
