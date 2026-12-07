import sys
from collections import defaultdict
from split import move, act_pi, act_pibar, w0word
n=int(sys.argv[1]); N=2*n; y=int(sys.argv[2]); y2=int(sys.argv[3])
fs=[(1,range(1,n)),(0,[n]),(1,range(n+1,2*n))]
def apply(vec):
    for b,J in fs:
        for i in w0word(list(J)): vec=(act_pibar if b else act_pi)(vec,i)
    return vec
W=lambda yy: tuple(range(1,n+1))+(yy,)+tuple(range(2,n+1))
s,g=W(y),W(y2); z=apply({s:1})
st={(s,g)}; fr=[(s,g)]
while fr:
    nf=[]
    for (a,b) in fr:
        for i in range(1,N):
            t=(move(a,i),move(b,i))
            if t not in st: st.add(t); nf.append(t)
    fr=nf
par={}
def f(x):
    while par.setdefault(x,x)!=x: x=par[x]
    return x
for a,b in st: par[f((0,a))]=f((1,b))
comps=defaultdict(list)
for a,b in st: pass
for k in list(par): comps[f(k)].append(k)
print('orbit',len(st),'comps',len(comps))
S=lambda w:''.join(map(str,w))
for r,C in comps.items():
    tot=sum(z.get(k[1],0) for k in C if k[0]==0)
    zs=[(S(k[1]),z[k[1]]) for k in C if k[0]==0 and k[1] in z]
    if zs: print('comp size',len(C),'zsum',tot,'nz',len(zs), zs[:8])
