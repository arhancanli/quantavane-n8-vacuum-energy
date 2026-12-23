# Exact integers. A true vacuum: the SO(6,2) gauging at its symmetric point (Table 2 of arXiv:1307.4389). A1 = identity, A_i^{jkl} = J_ij J_kl - J_ik J_jl + J_il J_jk (up to phases).
import numpy as np, itertools, time, sys
ok=[]
t0=time.time(); e=lambda s,*a: np.einsum(s,*a,optimize=True); I=np.eye(8,dtype=np.int64)
J=np.zeros((8,8),dtype=np.int64)
for k in range(4): J[2*k,2*k+1]=1; J[2*k+1,2*k]=-1
A=e('ij,kl->ijkl',J,J)-e('ik,jl->ijkl',J,J)+e('il,jk->ijkl',J,J)
B=e('iabc,labc->il',A,A); C=e('miab,mkab->ik',A,A)
ok+=[(B==18*I).all(),(C==18*I).all()]
print('Ward identity B = 18 A1A1+ :',(B==18*I).all(),'; (A.8) C = 2 A1.A1 + 2 A1A1+ :',(C==18*I).all())
X=lambda p,q: int(e('ijk,rijk,rmnp,mnp->',p,A,A,q))-9*int(e('ijk,mrij,knpr,mnp->',p,A,A,q))-9*int(e('ijk,im,nrsj,kprs,mnp->',p,I,A,A,q))-9*int(e('ijk,im,jn,ukrs,uprs,mnp->',p,I,I,A,A,q))+int(np.trace(B))*int((p*q).sum())
rng=np.random.default_rng(0)
def asy():
    x=rng.integers(-3,4,(8,8,8)); return sum(s*x.transpose(p) for s,p in ((1,(0,1,2)),(1,(1,2,0)),(1,(2,0,1)),(-1,(1,0,2)),(-1,(0,2,1)),(-1,(2,1,0))))
x4=[X(asy(),asy()) for _ in range(4)]; ok.append(not any(x4)); print('constraint (A.4) on 4 random pairs:',x4)
E=e('ikab,ljab->ijkl',A,A); W=-(E-E.transpose(1,0,2,3)-E.transpose(0,1,3,2)+E.transpose(1,0,3,2)); h=2*I
sg=0; moments=[0]*5
for n in range(9):
    S=list(itertools.combinations(range(8),n)); ix={s:k for k,s in enumerate(S)}; O2=np.zeros((len(S),)*2,dtype=np.int64)   # 2*O = (n+1)[h] - [W]
    for s in S:
        O2[ix[s],ix[s]]+=(n+1)*2*n
        for a,b in itertools.combinations(range(n),2):
            r=[x for x in s if x not in (s[a],s[b])]
            for k,l in itertools.combinations(range(8),2):
                v=W[s[a],s[b],k,l]
                if v and k not in r and l not in r:
                    t=[k,l]+r; o=sorted(t); sign=(-1)**(a+b-1)*(-1)**sum(t[i]>t[j] for i in range(len(t)) for j in range(i+1,len(t)))
                    O2[ix[s],ix[tuple(o)]]-=sign*v
    ev=np.rint(np.linalg.eigvalsh(O2)/2).astype(int); assert np.allclose(ev*2,np.linalg.eigvalsh(O2))
    want=sorted(2*(sum(1 if i%2 else -1 for i in s))**2 for s in S); u,c=np.unique(ev,return_counts=True)
    ok.append(sorted(ev.tolist())==want); print('n=%d'%n,dict(zip(u.tolist(),c.tolist())),'= 2 Q^2:',sorted(ev.tolist())==want)
    for k in range(5): moments[k]+=(-1)**n*sum(int(x)**k for x in ev)
print('Str M^{2k}, k=0..4:',moments,' 40320*2^4 =',40320*16,' time %.2f'%(time.time()-t0))
ok.append(moments==[0,0,0,0,40320*16]); ok=all(bool(x) for x in ok); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
