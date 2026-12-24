"""EXACT, for all y, rho, chi (and for y = 0 with B), in the notation of the paper and without the 56-dimensional formalism:
the equations B = 9h, C = h + tau, (X), (S) for the shifts of the family, and the spectrum of the two-body operator M^2 = (n+1)/2 [h] - 1/2 [W] on the n-particle states, n = 1..4,
with the goldstinos at the mass of the gravitino and the Goldstone bosons at the mass of the vector.   Usage: exact3.py [y0|family]"""
import sys,time,itertools; t0=time.time()
import numpy as np
from polyfam import *
from e7lib import P2,P3,P4,I2,I3,sgn,full
ok=[]
def rep(name,good): ok.append(bool(good)); print('ok ' if good else 'FAILED',name)
st={0:[()],1:[(i,) for i in range(8)],2:P2,3:P3,4:P4}; ix={n:{s:i for i,s in enumerate(v)} for n,v in st.items()}
def lower(n,k):                                                  # annihilation of k particles: array (C(8,k), states of n-k, states of n)
    B=np.zeros((len(st[k]),len(st[n-k]),len(st[n])))
    for s,j in ix[n].items():
        for r in itertools.combinations(s,k): rest=tuple(x for x in s if x not in r); B[ix[k][r],ix[n-k][rest],j]=sgn(r+rest)
    return B
LOW={(n,k):lower(n,k) for n in range(1,5) for k in range(1,4) if k<=n}
def lift(T,n,k):                                                 # [T] on n particles; T: polynomial with matrices on ordered k-tuples (lower, upper)
    B=LOW[n,k]; a,b,c=B.shape; R=B.reshape(a,b*c)
    return pmap(T,lambda v:np.einsum('pbi,pbj->ij',B,(v@R).reshape(a,b,c),optimize=True))
def low(D): return pmap(D,np.conj)
for mode in (sys.argv[1:] or ['family','y0']):
    set_mode(mode); A1,A2=shifts(); print('all y, rho, chi' if mode=='family' else 'y = 0 with rho, c, B')
    F={k:full(v) for k,v in A2.items()}; a=lambda D,s,sh:{k:np.einsum(s,v).reshape(sh) for k,v in D.items()}; Fb=low(F); I8=np.eye(8)
    h=pmap(pmul(low(A1),{k:v.T for k,v in A1.items()}),lambda v:2*v); tau=pmap(h,lambda v:np.trace(v).reshape(1,1)); ti=lambda n:{k:v[0,0]*np.eye(n) for k,v in tau.items()}
    rep('trace of A_i^{ikl} = 0, A_ij symmetric',all(not np.einsum('iikl->kl',v).any() for v in F.values()) and all(np.array_equal(v,v.T) for v in A1.values()))
    B=pmul(a(F,'iabc->iabc',(8,512)),a(Fb,'labc->abcl',(512,8))); rep('B = 9h',padd(B,h,-9)=={})
    C=pmul(a(F,'mkab->kmab',(8,512)),a(Fb,'miab->mabi',(512,8))); C=pmap(C,np.transpose); rep('C = h + tau',padd(padd(C,h,-1),ti(8),-1)=={})
    E=pmul(a(F,'ikab->ikab',(64,64)),a(Fb,'ljab->ablj',(64,64))); E={k:v.reshape(8,8,8,8).transpose(0,3,1,2) for k,v in E.items()}                       # E_ij^kl = A_i^{kab} Abar^l_{jab}
    W=pmap(E,lambda e:-(e-e.transpose(1,0,2,3)-e.transpose(0,1,3,2)+e.transpose(1,0,3,2))); p,q=np.array(P2).T; W2=pmap(W,lambda w:w[p,q][:,p,q])
    I3m=pmul(pmap(A2,lambda v:v.conj().T),A2)                                                                                                       # I_ijk^mnp = Abar^r_ijk A_r^mnp
    G=pmul(a(F,'inpr->inpr',(512,8)),a(Fb,'mjkr->rmjk',(8,512))); G={k:v.reshape((8,)*6) for k,v in G.items()}; II={}                                   # A_i^{npr} Abar^m_{jkr}
    t=np.array(P3); rows=t[:,None,:]; cols=t[None,:,:]
    for x in range(3):
        for z in range(3):
            j,k_=[w for w in range(3) if w!=x]; n,p_=[w for w in range(3) if w!=z]
            II=padd(II,{k:v[rows[...,x],cols[...,n],cols[...,p_],cols[...,z],rows[...,j],rows[...,k_]] for k,v in G.items()},(-1)**(x+z))
    x3=padd(padd(padd(I3m,II,-1),lift(W2,3,2),.25),lift(C,3,1),-.5); x3=padd(x3,{k:v*1.5 for k,v in ti(56).items()}); rep('(X) [I] - II + [W]/4 - [C]/2 + a/6 = 0, with a = 9 tau',x3=={})
    AA=pmul(a(F,'jkab->jabk',(512,8)),A2); H={}; EPS=np.zeros((56,64,56))                                                                           # A_j^{kab} A_k^{cde}, epsilon_{mnp ab cde}
    for s,i in I3.items():
        r=[w for w in range(8) if w not in s]
        for u in itertools.combinations(r,2): v=tuple(w for w in r if w not in u); e=sgn(s+u+v); EPS[i,8*u[0]+u[1],I3[v]]=6*e; EPS[i,8*u[1]+u[0],I3[v]]=-6*e
    S=pmap(AA,lambda v:np.einsum('jxc,ixc->ji',v.reshape(8,64,56),EPS,optimize=True)); R=pmul(low(A1),pmap(A2,np.conj)); rep('(S) epsilon A A = -24 A_jk Abar^k_mnp',len(S)>0 and padd(S,R,24)=={})
    rep('control: (S) with the other sign is violated',padd(S,R,-24)!={})
    g,v=spectrum('3/2'),spectrum('1'); exp={1:g,2:v,3:merge(spectrum('1/2'),g),4:merge(spectrum('0'),eaten(True))}
    for n in range(1,5):
        M=pmap(lift(h,n,1),lambda v:(n+1)/2*v); M=padd(M,lift(W2,n,2),-.5) if n>1 else M
        good,ns=check_spectrum(M,[W8[list(s)].sum(0) for s in st[n]],exp[n],2); rep('M^2 on %d-particle states, %d charge sectors, all %d eigenvalues as in the table'%(n,ns,len(st[n])),good)
print('%.1f s'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
