"""Test the word-level vanishing criterion (CRIT):
  v_u . pibar_z != 0  <=>  every pair of positions p<q inverted by z has u_p < u_q (strictly),
where z is applied as positional swaps (right action) along a reduced word, and 'pairs inverted by z' are the
original positions whose order z reverses.  Exhaustive over all u in [n]^N and all z in S_N."""
import sys, itertools
from common import *
N,n=int(sys.argv[1]),int(sys.argv[2])
# all permutations with a reduced word (BFS in right weak order)
red={tuple(range(N)):[]}; fr=[tuple(range(N))]
while fr:
    nf=[]
    for p in fr:
        for i in range(1,N):
            if p[i-1]<p[i]:
                q=p[:i-1]+(p[i],p[i-1])+p[i+1:]
                if q not in red: red[q]=red[p]+[i]; nf.append(q)
    fr=nf
bad=0; tot=0
for p,word in red.items():
    invpairs=[(a,b) for i,a in enumerate(p) for b in p[i+1:] if a>b]   # p = arrangement of original positions
    for u in itertools.product(range(1,n+1),repeat=N):
        pred=all(u[b]<u[a] for a,b in invpairs)          # a>b : original b < a, b must carry the smaller letter
        v={u:1}
        for i in word:
            v=act(v,i,1)
            if not v: break
        tot+=1
        if bool(v)!=pred: bad+=1
print(f'N={N} n={n}: {len(red)} perms x {n**N} words = {tot} cases, CRIT violations: {bad}')
