"""Check the decomposition used in the Support Lemma sketch: for w=12..n.t with t_2<..<t_m and t_1>=t_2,
  v_w . P.pi_n.Q  =  sum_{c<t_2} eps_c  v_{u_c}.pibar_{w0(J)},  u_c = incr([n]-c).t_1.c.t',  eps_c=(-1)^(n-c),
and v_w.P.pi_n.Q = 0 when t_2..t_m is not strictly increasing, or t_1<t_2 fails AND ... (all non-increasing-tail cases covered)."""
import sys, itertools
from common import *
bad=0; cnt=0
for n in range(3,7):
    for m in range(2,n+1):
        N=n+m; fs,_=factors(n,m); pre=fs[:len(w0word(1,n-1))+1+len(w0word(n+1,N-1))]
        J=[(i,1) for i in w0word(1,n-2)+w0word(n+1,N-1)]
        for t in itertools.product(range(1,n+1),repeat=m):
            if all(t[k]<t[k+1] for k in range(m-1)): continue     # increasing tails: allowed set, nothing to check
            lhs=apply({tuple(range(1,n+1))+t:1},pre); cnt+=1
            if not all(t[k]<t[k+1] for k in range(1,m-1)):
                bad+= bool(lhs); continue
            rhs={}
            for c in range(1,t[1]):
                u=tuple(z for z in range(1,n+1) if z!=c)+(t[0],c)+t[1:]
                for w,k in apply({u:1},J).items(): rhs[w]=rhs.get(w,0)+(-1)**(n-c)*k
            rhs={w:k for w,k in rhs.items() if k}
            bad+= (lhs!=rhs)
        print(n,m,'cases so far',cnt,'mismatches',bad,flush=True)
