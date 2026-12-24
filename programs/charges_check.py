# EXACT, finite. For all integer charges 0 < w1 < w2 < w3 < w4 <= 14 the components A_i^{jkl} that are invariant under the U(1) are the 24 components A_i^{i n+ n-},
# eight more for every sum relation +-w1+-w2+-w3+-w4 = 0, and two more for every relation 2w_m = +-w_n+-w_q with three different m, n, q.
import itertools
bad=0; n=0; cnt={}
for w in itertools.combinations(range(1,15),4):
    we=[s*x for x in w for s in (1,-1)]; sl=[(i,t) for i in range(8) for t in itertools.combinations(range(8),3) if sum(we[j] for j in t)==we[i]]; ex=[x for x in sl if not (x[0] in x[1])]
    r1=sum(1 for s in itertools.product((1,-1),repeat=3) if w[0]+s[0]*w[1]+s[1]*w[2]+s[2]*w[3]==0)
    r4=sum(1 for m in range(4) for a,b in itertools.combinations([k for k in range(4) if k!=m],2) for s,t in itertools.product((1,-1),repeat=2) if 2*w[m]==s*w[a]+t*w[b])
    std=len(sl)-len(ex); n+=1; bad+=(std!=24) or (len(ex)!=8*r1+2*r4); cnt[r1,r4]=cnt.get((r1,r4),0)+1
print('charge sets',n,'violations',bad,'number of sets by (sum relations, relations 2w_m = +-w_n+-w_q):',dict(sorted(cnt.items()))); print('RESULT ALL CHECKS PASSED' if bad==0 else 'RESULT FAILED'); raise SystemExit(bad!=0)
