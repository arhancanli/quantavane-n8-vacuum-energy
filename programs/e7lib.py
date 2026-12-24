"""The 56x56 matrices of e7(7) in the SU(8) basis for given fermion shifts, and the variation of the shifts under the 70 non-compact generators.
56 = (x^{ij}, y_{ij}), i<j.  An element of e7(7): dx = Lam^2(L) x + S y, dy = -Lam^2(L)^T y + *S x, with L in su(8) and a self-dual four-form S.
Embedding tensor: X_M = 56 matrices built from T_i^{jkl} (de Wit, Samtleben, Trigiante, arXiv:0705.2101, (3.28); Dall'Agata, Zwirner, arXiv:1205.4711, (2.5)).
Shifts: A1 = A^{ij} (8,8), upper indices; A2 = A_i^{jkl} as (8,56), ordered triples jkl.  Potential: V = -3/4 |A1|^2 + 1/4 |A2|^2 (ordered triples).
With Gaussian integers as input every number below is a Gaussian integer far below 2^53, except in variation(), whose results have denominators that divide 42."""
import numpy as np, itertools as it
P2=list(it.combinations(range(8),2)); I2={p:i for i,p in enumerate(P2)}
P3=list(it.combinations(range(8),3)); I3={p:i for i,p in enumerate(P3)}
P4=list(it.combinations(range(8),4)); I4={p:i for i,p in enumerate(P4)}
D8=np.eye(8); O3=np.array(P3).T; K2,L2_=np.array(P2).T
def sgn(p):
    p=list(p)
    if len(set(p))<len(p): return 0
    s=1
    for i in range(len(p)):
        for j in range(i): s*=-1 if p[j]>p[i] else 1
    return s
# Lam^2 of an 8x8 matrix, as a linear map 64 -> 28*28; its transpose is 6 times the inverse on traceless matrices
LAM=np.zeros((784,64))
for (i,j),p in I2.items():
    for (m,n),q in I2.items():
        r=28*p+q
        if j==n: LAM[r,8*i+m]+=1
        if j==m: LAM[r,8*i+n]-=1
        if i==m: LAM[r,8*j+n]+=1
        if i==n: LAM[r,8*j+m]-=1
# four-form with 70 components -> 28x28 matrix; duality matrix STAR: S_low = STAR S_up
FORM=np.zeros((784,70)); STAR=np.zeros((70,70))
for (i,j),p in I2.items():
    for (k,l),q in I2.items():
        s=sgn((i,j,k,l))
        if s: FORM[28*p+q,I4[tuple(sorted((i,j,k,l)))]]=s
for t,p in I4.items():
    c=tuple(x for x in range(8) if x not in t); STAR[p,I4[c]]=sgn(t+c)
ISTAR=np.linalg.inv(STAR).round()
SLOW=np.zeros((28*70,8*56))                      # four-form part of X^{kl}: delta^k_m Abar^l_{npq}, antisymmetrized, minus (k<->l)
for (k,l),p in I2.items():
    for t,q in I4.items():
        for pos in range(4):
            r=t[:pos]+t[pos+1:]; s=(-1)**pos
            if t[pos]==k: SLOW[70*p+q,56*l+I3[r]]+=s
            if t[pos]==l: SLOW[70*p+q,56*k+I3[r]]-=s
def full(A2):                                    # (8,56) -> (8,8,8,8)
    r=np.zeros((8,8,8,8),complex)
    for t,q in I3.items():
        for pm in it.permutations(range(3)): r[(slice(None),)+tuple(t[k] for k in pm)]=sgn(pm)*A2[:,q]
    return r
def build(A1,A2):
    """X^{kl}, k<l: matrix L (28,8,8), four-form with upper indices (28,70), with lower indices (28,70). X_{kl} is the complex conjugate."""
    T=np.einsum('ik,lj->ijkl',D8,A1)-np.einsum('il,kj->ijkl',D8,A1)-full(A2)
    L=np.array([T[:,:,k,l].T for k,l in P2]); low=(SLOW@A2.conj().reshape(-1)).reshape(28,70); return L,low@ISTAR.T,low
def theta(T):                                    # the two halves of the embedding tensor: lines X^{kl} and X_{kl}, columns (L, four-form)
    L,up,low=T; return np.concatenate([L.reshape(28,64),up],1),np.concatenate([-np.swapaxes(L.conj(),1,2).reshape(28,64),low.conj()],1)
OM=np.block([[np.zeros((28,28)),np.eye(28)],[-np.eye(28),np.zeros((28,28))]])
def linear_defect(T):
    """largest entry of X_(MNP) and X_MN^M: zero if the linear constraint (representation 912) holds"""
    L,up,low=T; u=(L.reshape(-1,64)@LAM.T).reshape(28,28,28); d=-u.transpose(0,2,1); b=(up@FORM.T).reshape(28,28,28); c=(low@FORM.T).reshape(28,28,28)
    blk=lambda a,b,c,d:np.concatenate([np.concatenate([a,b],2),np.concatenate([c,d],2)],1); R=np.concatenate([blk(d.conj(),c.conj(),b.conj(),u.conj()),blk(u,b,c,d)])
    X=R.transpose(0,2,1)@OM; return max(abs(X+X.transpose(1,2,0)+X.transpose(2,0,1)).max(),abs(np.einsum('mmn->n',R)).max())
N70=[]                                           # the 70 non-compact generators: S_low = conj(S_up)
for t in P4:
    if 0 in t:
        for w in (1,1j): S=np.zeros(70,complex); S[I4[t]]=w; N70.append(S+ISTAR@S.conj())
N70=np.array(N70); assert np.array_equal(N70@STAR.T,N70.conj())
NXY=(N70@FORM.T).reshape(-1,28,28); NYX=(N70.conj()@FORM.T).reshape(-1,28,28)
def variation(T):
    """variation of the shifts under the 70 non-compact generators: arrays (70,8,8), (70,8,56)"""
    L,up,low=T; b=(up@FORM.T).reshape(28,28,28); c=(low@FORM.T).reshape(28,28,28)
    M=np.einsum('aij,kjl->akil',NXY,c,optimize=True)-np.einsum('kij,ajl->akil',b,NYX,optimize=True)
    l=(M.reshape(-1,784)@LAM).reshape(70,28,8,8)/6+np.einsum('aik,inm->akmn',NXY,L.conj(),optimize=True)
    T_=np.zeros((70,8,8,8,8),complex); t=l.transpose(0,1,3,2).transpose(0,2,3,1); T_[:,:,:,K2,L2_]=t; T_[:,:,:,L2_,K2]=-t
    a1=np.einsum('aijil->alj',T_)/7; a2=np.einsum('ik,alj->aijkl',D8,a1)-np.einsum('il,akj->aijkl',D8,a1)-T_
    return a1,a2[:,:,O3[0],O3[1],O3[2]]
vec=lambda a1,a2:np.concatenate([a1.reshape(-1,64),a2.reshape(-1,448)],1)
METRIC=np.concatenate([-.75*np.ones(64),.25*np.ones(448)])
