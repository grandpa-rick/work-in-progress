"""B-half test for a_{n,m}, exact, via down-sets (no n^N enumeration).
Given Supp(a) (from supp_{n}_{m}.json, computed exactly by supp.py), a.1_nu in B is implied by   [PROVE295 single-weight criterion]
  (I_nu) no word below a support word of weight nu is a cross S-word (Asc(w) in S(mu') for some mu' != nu), and
  (O_nu) no word below a support word of weight != nu has Asc(w) in S(nu).
"below" = reaches it by moves = in its down-set.  Reports per support weight nu, and the all-C version (a.1_C in B for all C)."""
import sys, json, time
from common import *
n,m=int(sys.argv[1]),int(sys.argv[2]); N=n+m; t0=time.time()
supp=[tuple(int(c) for c in k) for k in json.load(open(f'supp_{n}_{m}.json'))]
H=tuple(range(n-m+2,n+1)); s=tuple(range(1,n+1))+(n,)+H; mu=wt(s,n)
down={u:downset(u) for u in supp}
print(f'(n,m)=({n},{m}) |Supp|={len(supp)} down-set sizes {sorted(len(d) for d in down.values())} t={time.time()-t0:.1f}s',flush=True)
weights=sorted({wt(u,n) for u in supp})
crossbelow={u:[w for w in down[u] if is_cross(w,n)] for u in supp}
allC=all(not v for v in crossbelow.values())
print(' all-C (no cross S-word below any support word):',allC)
for u in supp:
    if crossbelow[u]: print('   cross words below',S_(u),':',len(crossbelow[u]),'e.g.',[S_(w) for w in sorted(crossbelow[u])[:4]])
for nu in weights:
    Snu=Sset(nu)
    I_ok=all(not crossbelow[u] for u in supp if wt(u,n)==nu)
    Obad=[(S_(u),S_(w)) for u in supp if wt(u,n)!=nu for w in down[u] if asc(w)<=Snu]
    tag=' <== mu (witness weight)' if nu==mu else ''
    print(f'  nu={nu}: I_ok={I_ok} O_ok={not Obad} => a.1_nu in B: {I_ok and not Obad}{tag}', ('O-leaks e.g. '+str(Obad[:3])) if Obad else '')
print(f' t={time.time()-t0:.1f}s')
