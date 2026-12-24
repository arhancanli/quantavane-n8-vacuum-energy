"""Second program for the family of vacua, written independently: real SL(8) basis of e7(7), embedding tensor given by symmetric matrices, rho = 0, all y. It shares no code with the other programs.
Integers are held in double precision, all below 2^53.   Needs numpy and scipy.   Usage: second_sl8.py [constraints | masses]
Embedding tensor: theta = a + d, xi = b + c (blocks 4+4), projected on weight +1 of the generator t_1234 + t_5678;
a = diag(D,D,D,-E), b = diag(E,E,E,-D), c = P eta, d = R eta, eta = diag(1,1,-1,-1), D = (u+1)(u+3), E = (u-1)(3-u), P = (3-u)(u+1), R = (u-1)(u+3), y = (3/u-u)/2.
All entries are polynomials of degree 2 in u; quadratic expressions of degree 4 that vanish at 7 points vanish for all u."""
import sys,time,itertools as it; t0=time.time()
import numpy as np, scipy.sparse as sp
ok=[]
def rep(name,good,info=''): ok.append(bool(good)); print('ok  ' if good else 'FAILED ',name,info,flush=True)
P2=list(it.combinations(range(8),2)); ix={p:i for i,p in enumerate(P2)}
def sgn(p):
    s=1
    for i in range(len(p)):
        for j in range(i): s=-s if p[j]>p[i] else s
    return s
A=np.array([p[0] for p in P2]); B=np.array([p[1] for p in P2]); d8=np.eye(8)
def sl(L):
    x=L[A][:,A]*d8[B][:,B]-L[A][:,B]*d8[B][:,A]+L[B][:,B]*d8[A][:,A]-L[B][:,A]*d8[A][:,B]; m=np.zeros((56,56)); m[:28,:28]=x; m[28:,28:]=-x.T; return m
def four(S):                                                     # generator of a four-form {(abcd): value}
    m=np.zeros((56,56))
    for q,v in S.items():
        r=tuple(k for k in range(8) if k not in q); e=sgn(q+r)
        for o,f,w in ((28,q,v),(0,r,v*e)):
            for c in it.combinations(range(4),2): c2=tuple(k for k in range(4) if k not in c); m[o+ix[f[c[0]],f[c[1]]],(28-o)+ix[f[c2[0]],f[c2[1]]]]+=sgn(c+c2)*w
    return m
SX=lambda X:sp.csr_matrix(X.reshape(56,3136)); I56=sp.identity(56,format='csr')
def gaug(th,xi,s):                                               # X_[AB] from theta, X^[AB] from xi
    X=np.zeros((56,56,56))
    for n,(a,b) in enumerate(P2):
        L=np.zeros((8,8)); L[a]+=th[b]; L[b]-=th[a]; X[n]=sl(L); L=np.zeros((8,8)); L[:,b]+=xi[a]; L[:,a]-=xi[b]; X[28+n]=s*sl(L)
    return SX(X)
Om=np.zeros((56,56)); Om[:28,28:]=np.eye(28); Om[28:,:28]=-np.eye(28)
def op(T): T=sp.csr_matrix(T); return (sp.kron(T,I56)-sp.kron(I56,T.T)).T.tocsr(),T.T.tocsr()
act=lambda o,X:X@o[0]-o[1]@X                                     # action of a generator on X_M
def linear(X): Z=(X.toarray().reshape(56,56,56).transpose(0,2,1)@Om.T); return max(abs(Z-Z.transpose(0,2,1)).max(),abs(Z+Z.transpose(1,2,0)+Z.transpose(2,0,1)).max())
def quadratic(X): c=X.toarray(); c=c[:,abs(c).max(0)>0]; return abs(c[:28].T@c[28:]-c[28:].T@c[:28]).max()
NC=[]                                                            # 70 non-compact generators, symmetric integer matrices
for a,b in P2: L=np.zeros((8,8)); L[a,b]=L[b,a]=1; NC.append(sl(L))
for k in range(1,8): NC.append(sl(np.diag([float((-1)**bin(k&j).count('1')) for j in range(8)])))
for q in it.combinations(range(8),4):
    if q[0]==0: r=tuple(k for k in range(8) if k not in q); NC.append(four({q:1.,r:float(sgn(q+r))}))
NC=np.array(NC); Nm=np.einsum('imn,jnm->ij',NC,NC); sN=np.sqrt(np.diag(Nm)/24); assert not (NC-NC.transpose(0,2,1)).any() and not (Nm-24*np.diag(sN**2)).any()
PT=np.arange(3136).reshape(56,56).T.ravel(); NO=[op(T) for T in NC]; s0=next(s for s in (1,-1) if linear(gaug(np.eye(8),np.diag(np.arange(8.)),s))==0)
def family():                                                    # coefficients of D, E, P, R
    G=op(four({(0,1,2,3):1.,(4,5,6,7):1.})); eta=np.diag([1.,1,-1,-1]); o=np.zeros((4,4)); f=lambda a,d:np.block([[a,o],[o,d]]); a1,a2=np.diag([1.,1,1,0]),np.diag([0.,0,0,-1]); out=[]
    for th,xi in ((f(a1,o),f(a2,o)),(f(a2,o),f(a1,o)),(f(o,o),f(o,eta)),(f(o,eta),f(o,o))):
        X=gaug(th,xi,s0); Y=act(G,X); assert abs(act(G,Y)-X).max()==0; out.append(X+Y)      # only weights +1 and -1
    return out
co=lambda u:np.array([(u+1)*(u+3),(u-1)*(3-u),(3-u)*(u+1),(u-1)*(u+3)],float)
def potential(Xs,hessian=True):
    """V proportional to X_MN^P X_MN^P + 7 X_MN^P X_MP^N; quadratic forms in the coefficients of Xs: V, gradient, Hessian"""
    n=len(Xs); Kt=np.array([[(X@Y[:,PT].T).toarray() for Y in Xs] for X in Xs]); X0=sp.vstack([X.reshape(1,-1).tocsr() for X in Xs]).tocsr(); dX=sp.vstack([act(o,X).reshape(1,-1).tocsr() for X in Xs for o in NO]).tocsr()
    V=(X0@X0.T).toarray()+7*np.einsum('klmm->kl',Kt); g=2*(X0@dX.T).toarray().reshape(n,n,70)-14*np.einsum('klmn,imn->kli',Kt,NC)
    if not hessian: return V,g,None
    M=np.array([[(NC@K).transpose(0,2,1).reshape(70,-1)@NC.reshape(70,-1).T for K in r] for r in Kt]); return V,g,4*(dX@dX.T).toarray().reshape(n,70,n,70).transpose(0,2,1,3)+14*(M+M.transpose(0,1,3,2))
def constraints():
    X=gaug(np.eye(8),0*d8,s0); V,g,H=potential([X]); w=np.linalg.eigvalsh(H[0,0]/np.outer(sN,sN)); rep('calibration, SO(8): V < 0, dV = 0, all 70 scalars have the same negative mass',V[0,0]<0 and not g.any() and np.ptp(w)<1e-9*abs(w[0]) and w[0]<0)
    Xs=family(); V,g,_=potential(Xs,False); bad=[0,0,0,0]
    for u in range(-3,4):
        c=co(u); Y=sum(k*x for k,x in zip(c,Xs)); bad=[max(p,q) for p,q in zip(bad,(linear(Y),quadratic(Y),abs(c@V@c),abs(np.einsum('i,j,ijk->k',c,c,g)).max()))]
    for name,b in zip(('linear constraint','quadratic constraint','V = 0','dV = 0, 70 components'),bad): rep(name+', all y',b==0)
    c=co(0)+np.array([1.,0,0,0]); rep('control: V is not zero if D is changed',c@V@c!=0)
    for u,y,want in ((3**.5,'0',(25,5,4)),(1.2,'0.65',(28,7,5)),(1.,'1',(28,4,5)),(.6,'2.2',(28,4,8))):       # floating point
        X=sum(k*x for k,x in zip(co(u),Xs)).toarray(); s=np.linalg.eigvalsh(X@X.T); T=X.reshape(56,56,56); w=np.linalg.eigvalsh(np.einsum('mab,nba->mn',T,T,optimize=True)); e=1e-9*abs(w).max()
        got=(int((s>1e-9*s[-1]).sum()),int((w>e).sum()),int((w<-e).sum())); rep('gauge algebra at y = %s: dimension %d, trace form of the 56 has signature (+%d,-%d)'%((y,)+got),got==want,'(floating point)')
PR=[8388593,8388587,8388581,8388571,8388547,8388539,8388473,8388461,8388451,8388449]
def prove(name,mats,eigs,mult):
    """the product of (M(u) - eigenvalue) is zero at more integers u than its degree, modulo primes whose product exceeds twice the size of the entries, so it vanishes for all u; multiplicities at u = 1.234"""
    n=len(eigs(2)); good=True
    for u in range(-2*n-1,2*n+2):
        m=mats(u); assert abs(m-np.rint(m)).max()==0 and abs(m).max()<2**52; e=[int(x) for x in eigs(u)]; bound=1; k=0; q=1
        for x in e: bound*=int(np.sqrt((m*m).sum()))+1+abs(x)
        while q<=2*bound: q*=PR[k]; k+=1
        for p in PR[:k]:
            Q=np.eye(len(m)); r=(m.astype(np.int64)%p).astype(float)
            for x in e: Q=np.mod(Q@np.mod(r-(x%p)*np.eye(len(m)),p),p)
            good&=not Q.any()
    w=np.linalg.eigvalsh(mats(1.234)); got=[int((abs(w-x)<1e-7*max(eigs(1.234))).sum()) for x in eigs(1.234)]; rep(name,good and got==mult,'numbers '+str(got))
def masses():
    assert all(all(p%q for q in range(3,2897,2)) for p in PR); Xs=family(); V,g,H=potential(Xs); W=lambda u:np.einsum('i,j,ijkl->kl',co(u),co(u),H)*np.outer(2/sN,2/sN); L=int(round(np.linalg.eigvalsh(W(1.5)).max()/96/1.5**2))
    prove('scalars, all y: M^2 = 0, 4y^2, 4+y^2, 4+4y^2, 8, 12 (up to a common factor, Goldstone bosons included)',W,lambda u:[2*L*k for k in (0,4*(3-u*u)**2,16*u*u+(3-u*u)**2,16*u*u+4*(3-u*u)**2,32*u*u,48*u*u)],[29,6,16,4,9,6])
    Pn=[(X+X[:,PT])/2 for X in Xs]; K=np.array([[(a@b.T).toarray() for b in Pn] for a in Pn])
    prove('vectors, all y: M^2 = 0, 4y^2, 4, 4+y^2, 8 (up to a common factor, 28 zeros of the dual vectors included)',lambda u:4*np.einsum('i,j,ijkl->kl',co(u),co(u),K),lambda u:[L//56*k for k in (0,4*(3-u*u)**2,16*u*u,16*u*u+(3-u*u)**2,32*u*u)],[33,2,2,16,3])
for part in (sys.argv[1:] or ['constraints','masses']): {'constraints':constraints,'masses':masses}[part]()
print('%.1f s'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
