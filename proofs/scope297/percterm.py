"""Mechanism probe for the support lemma.  For w=12..n.t with t_2<..<t_m, t_1>=t_2 (non-increasing tail),
v_w.P.pi_n.Q = sum_{c<t_2} +- V_c,  V_c := A_{[n]-c} (pos 1..n-1) . t_1 (pos n) . A_{c u t'} (pos n+1..N),
A_X = alternating sum of arrangements of X (= v_{incr X}.pibar_{w0}).  Test whether pibar_x kills each V_c separately,
and record at which step of the reduced word of x it dies."""
import sys, itertools
from common import *
n,m=int(sys.argv[1]),int(sys.argv[2]); N=n+m; fs,xw=factors(n,m)
def A(X,off,N):  # returns list of (arrangement tuple, sign)
    X=sorted(X); out=[]
    for p in itertools.permutations(range(len(X))):
        inv=sum(1 for i in range(len(p)) for j in range(i+1,len(p)) if p[i]>p[j])
        out.append((tuple(X[k] for k in p),(-1)**inv))
    return out
H=tuple(range(n-m+2,n+1))
res={}
for t in itertools.product(range(1,n+1),repeat=m):
    if any(t[k]>=t[k+1] for k in range(1,m-1)) or t[0]<t[1]: continue
    tp=t[1:]; isy=(tp==H and t[0] in H)
    rows=[]
    for c in range(1,tp[0]):
        vec={}
        for a1,s1 in A([z for z in range(1,n+1) if z!=c],0,N):
            for a2,s2 in A([c]+list(tp),0,N):
                vec[a1+(t[0],)+a2]=s1*s2
        step=None; v=vec
        for k,i in enumerate(xw):
            v=act(v,i,1)
            if not v: step=k+1; break
        rows.append((c,step))
    res[t]=(isy,rows)
    print(S_(t),'y-type' if isy else '      ',' c:(dies after step k of x | None=survives):',rows)
