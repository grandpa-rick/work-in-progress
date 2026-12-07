"""Find d (pi_x or pibar_x, reduced word) s.t. a0.d kills O-survivors' images, and s.a0.d nonzero."""
import sys, itertools
from split import move, act_pi, act_pibar, w0word
n,N=4,7
a0=[(1,(1,2,3)),(0,(4,)),(1,(5,6))]
def app(vec,fs):
    for b,J in fs:
        for i in w0word(list(J)): vec=(act_pibar if b else act_pi)(vec,i)
        if not vec: break
    return vec
T=lambda s: tuple(int(c) for c in s)
surv=[T('1234323'),T('1234423'),T('1234424')]
imgs=[app({w:1},a0) for w in surv]; z=app({T('1234434'):1},a0)
# reduced words of all x in S_7
perm0=tuple(range(N)); red={perm0:()}; fr=[perm0]
while fr:
    nf=[]
    for x in fr:
        for i in range(N-1):
            if x[i]<x[i+1]:
                y=x[:i]+(x[i+1],x[i])+x[i+2:]
                if y not in red: red[y]=red[x]+(i+1,); nf.append(y)
    fr=nf
hits=[]
for x,rw in red.items():
    for b in (0,1):
        f=act_pibar if b else act_pi
        def ap(v):
            for i in rw:
                v=f(v,i)
                if not v: break
            return v
        if all(not ap(v) for v in imgs):
            zz=ap(z)
            if zz: hits.append((len(rw),b,rw,len(zz)))
hits.sort(); print(len(hits))
for h in hits[:15]: print(h)
