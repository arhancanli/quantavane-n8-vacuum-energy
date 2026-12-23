# Exact (integer arithmetic) check of the tensor identities behind the two-body theorem, one random pair of forms for each identity.
# A = A_i^{jkl}, Ab = A^i_{jkl} are treated as INDEPENDENT integer tensors (antisymmetric, traceless), so every line is a bilinear identity.
# phi^{I}, psi_{J}: random antisymmetric integer tensors; an operator is tested through its value on (phi,psi).
import numpy as np, itertools, math, time, sys
ok=[]
from fractions import Fraction as Q
t0=time.time(); rng=np.random.default_rng(5); e=lambda s,*a: np.einsum(s,*a,optimize=True)
def perms(n):
    for p in itertools.permutations(range(n)):
        s=1
        for i in range(n):
            for j in range(i): s*= -1 if p[j]>p[i] else 1
        yield s,p
def antisym(n):                       # random antisymmetric integer tensor
    X=np.zeros((8,)*n,dtype=np.int64); P=list(perms(n))
    for I in itertools.combinations(range(8),n):
        v=int(rng.integers(-3,4))
        for s,p in P: X[tuple(I[k] for k in p)]=s*v
    return X
def shift():                          # antisymmetric in last three, traceless (scaled by 6 to stay integer)
    X=np.stack([antisym(3) for _ in range(8)]); T=e('iikl->kl',X); d=np.eye(8,dtype=np.int64)
    return 6*X-(e('ij,kl->ijkl',d,T)+e('ik,lj->ijkl',d,T)+e('il,jk->ijkl',d,T))
A,Ab=shift(),shift(); assert not e('iikl->kl',A).any() and not e('iikl->kl',Ab).any()
eps=np.zeros((8,)*8,dtype=np.int8)
for s,p in perms(8): eps[p]=s
B=e('iabc,labc->il',A,Ab); C=e('miab,mkab->ik',Ab,A); a=int(np.trace(B)); one=np.eye(8,dtype=np.int64)
E=e('ikab,ljab->ijkl',A,Ab)                                   # A_i^{k ab} A^l_{j ab}
W=-(E-E.transpose(1,0,2,3)-E.transpose(0,1,3,2)+E.transpose(1,0,3,2))
F=e('tskl,tsij->ijkl',A,Ab); I3=e('rmnp,rijk->ijkmnp',A,Ab)
f=math.factorial; L='abcdefgh'
def lift(T,phi,psi):                  # value of the n-particle lift of the k-body operator T_{I}^{J}
    n=phi.ndim; k=T.ndim//2; r=L[:n-k]; return Q(int(e('ijm'[:k]+r+','+'ijm'[:k]+'xyz'[:k]+','+'xyz'[:k]+r+'->',phi,T,psi)),f(k)**2*f(n-k))
def idv(phi,psi): return Q(int((phi*psi).sum()),f(phi.ndim))
# --- Lambda^2 : 4 M_ij^kl of (2.13)
p2,q2=antisym(2),antisym(2)
M=Q(-1,6)*int(e('ij,inpq,jk,lnpq,kl->',p2,A,one,Ab,q2))+Q(1,2)*int(e('ij,ipqk,ljpq,kl->',p2,A,Ab,q2))
ok.append(bool(M==Q(1,6)*lift(B,p2,q2)-Q(1,2)*lift(W,p2,q2))); print('Lambda^2: 4M = [B]/6 - [W]/2          ',ok[-1])
# --- Lambda^3 : M M^dagger of (2.19) and the constraint tensor X of (A.4)
p3,q3=antisym(3),antisym(3)
def half(phi,X,up): # sqrt2/12 eps_{ijkpqr[lm}A_{n]}^{pqr} contracted with phi^{ijk}; returns tensor in lmn without sqrt2/12 and with sum over 3 cyclic terms (=3*antisym)
    Y=e('ijk,ijkpqrlm->pqrlm',phi,eps.astype(np.int64)); Z=e('pqrlm,npqr->lmn',Y,X); return Z+Z.transpose(1,2,0)+Z.transpose(2,0,1)
u=half(p3,A,0); w=half(q3,Ab,1)
# ordered matrix is 6M; sum_ord phi (6M)(6Mb)^T psi = (1/6)^2 * (1/6) * phi 6M 6Mb psi (full sums)
MMd=Q(int((u*w).sum()),1)*Q(2,144)*Q(1,9)*Q(36,216)
II=e('ijk,imnr,ljkr,lmn->',p3,A,Ab,q3)   # one representative; antisymmetry of phi, psi generates the 9 terms
IIv=Q(9*int(II),36); Iv=lift(I3,p3,q3)
ok.append(bool(MMd==Q(1,3)*lift(B,p3,q3)-lift(W,p3,q3)+2*IIv)); print('Lambda^3: M M+ = [B]/3 - [W] + 2 II     ',ok[-1])
X=Q(1,36)*(int(e('ijk,rijk,rmnp,mnp->',p3,Ab,A,q3))-9*int(e('ijk,mrij,knpr,mnp->',p3,Ab,A,q3))-9*int(e('ijk,im,nrsj,kprs,mnp->',p3,one,Ab,A,q3))-9*int(e('ijk,im,jn,ukrs,uprs,mnp->',p3,one,one,Ab,A,q3))+a*int((p3*q3).sum()))
ok.append(bool(X==Iv-IIv+Q(1,4)*lift(W,p3,q3)-Q(1,2)*lift(C,p3,q3)+Q(a,6)*idv(p3,q3))); print('Lambda^3: X(A.4) = I - II + [W]/4 - [C]/2 + a/6 ',ok[-1])
# --- Lambda^4 : scalar matrix (2.15) (A1 term left out: it is -1/2 A1.A1 times 1) and Goldstone matrix
p4,q4=antisym(4),antisym(4); dual=lambda x: e('abcd,abcdijkl->ijkl',x,eps.astype(np.int64))//24
def K(phi,psi): return Q(1,24)*(6*int(e('ijkl,iabm,njab,mnkl->',phi,A,Ab,psi))-Q(3,2)*int(e('ijkl,tsmn,tsij,mnkl->',phi,A,Ab,psi))+Q(5,24)*a*int((phi*psi).sum())-Q(2,3)*int(e('ijkl,imnp,qjkl,mnpq->',phi,A,Ab,psi)))
def tt(phi,psi): # 32 sum_{a<b} (phi.tbar^{ab})(t_ab.psi), t_ab^{mnpq}=delta_[a^[m A_b]^{npq]}, ordered sums
    l=e('ajkl,bjkl->ab',phi,Ab); r=e('anpq,bnpq->ab',psi,A); l=l-l.T; r=r-r.T; return Q(32*int((l*r).sum()),2*4*24*24)
val=Q(1,2)*(K(p4,q4)+K(dual(q4),dual(p4)))+tt(p4,q4)+tt(dual(q4),dual(p4))
ok.append(bool(val==-Q(1,2)*lift(W,p4,q4)+Q(1,4)*lift(B+C,p4,q4)-Q(a,12)*idv(p4,q4))); print('Lambda^4: scalars + Goldstones = -[W]/2 + [B+C]/4 - a/12 ',ok[-1])
ok.append(M!=0 and MMd!=0 and X!=0 and val!=0); print('all values are different from zero:',ok[-1],' time %.2f'%(time.time()-t0))
print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
