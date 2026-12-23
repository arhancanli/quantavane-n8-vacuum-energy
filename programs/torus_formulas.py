# Checks of the component formulas of the section on vacua with a torus of rank four (floating point, random complex data; every line is a polynomial identity)
import numpy as np, itertools, time, sys
ok=[]
def small(*d): ok.append(all(x<1e-11 for x in d)); return d if len(d)>1 else d[0]
t0=time.time(); rng=np.random.default_rng(11); e=lambda s,*a: np.einsum(s,*a,optimize=True)
idx=lambda m,s: 2*m+(0 if s>0 else 1)            # pair m=0..3, sign s
mu=np.abs(rng.normal(size=4))+.3; z=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)); np.fill_diagonal(z,0)
def tensors(z,mu):
    A=np.zeros((8,)*4,complex)                   # A_i^{jkl}
    for m in range(4):
        for s in (1,-1):
            i=idx(m,s)
            for n in range(4):
                if n==m: continue
                t=(i,idx(n,1),idx(n,-1))
                for p in itertools.permutations(range(3)):
                    sg=round(np.linalg.det(np.eye(3)[list(p)])); A[(i,)+tuple(t[k] for k in p)]=sg*s*z[m,n]
    A1=np.zeros((8,8),complex)
    for m in range(4): A1[2*m,2*m+1]=A1[2*m+1,2*m]=mu[m]
    return A,A1
A,A1=tensors(z,mu); Ab=A.conj(); assert abs(e('iikl->kl',A)).max()<1e-12
E=e('ikab,ljab->ijkl',A,Ab); W=-(E-E.transpose(1,0,2,3)-E.transpose(0,1,3,2)+E.transpose(1,0,3,2)); h=2*mu**2
G=np.zeros((4,4)); x=np.zeros((4,4)); dev=0
for m in range(4):
    for q in range(4):
        if m==q: continue
        r=[n for n in range(4) if n not in (m,q)]
        x[m,q]=mu[m]**2+mu[q]**2-abs(z[m,q])**2-abs(z[q,m])**2; G[m,q]=sum((z[m,n]*z[q,n].conj()).real for n in r)
        for s in (1,-1):
            for t in (1,-1):
                i,j=idx(m,s),idx(q,t); lhs=1.5*(h[m]+h[q])-.5*W[i,j,i,j]            # T4 on Lambda^2 (diagonal element)
                dev=max(dev,abs(lhs-(h[m]+h[q]+x[m,q]+2*s*t*G[m,q])))
print('Lambda^2, different pairs: M2 = h+h + x + 2 s t G, x = mu^2+mu^2-|z|^2-|z|^2 : max deviation %.1e'%small(dev))
dev=max(abs(3*h[m]-.5*W[2*m,2*m+1,2*m,2*m+1]-(3*h[m]-2*sum(abs(z[m])**2))) for m in range(4)); print('Lambda^2, pair (m+,m-): M2 = 3 h_m - 2 sum|z_mn|^2 : %.1e'%small(dev))
def form(I):
    p=np.zeros((8,8,8))
    for q in itertools.permutations(range(3)): p[tuple(I[k] for k in q)]=round(np.linalg.det(np.eye(3)[list(q)]))
    return p
def II(P,Q): return (9/36)*e('ijk,mrij,knpr,mnp->',form(P),Ab,A,form(Q))
def I3(P,Q): return e('ijk,rijk,rmnp,mnp->',form(P),Ab,A,form(Q))/36
dev=dev2=0
for m,q,r in itertools.combinations(range(4),3):
    for s,t,u in itertools.product((1,-1),repeat=3):
        S=(idx(m,s),idx(q,t),idx(r,u)); R=lambda a,b,c:(z[a,c]*z[b,c].conj()).real
        dev=max(dev,abs(II(S,S)+2*(s*t*R(m,q,r)+s*u*R(m,r,q)+t*u*R(q,r,m)))); dev2=max(dev2,abs(I3(S,S)))
print('Lambda^3, three pairs: II = -2(st Re z_mr z*_qr + su Re z_mq z*_rq + tu Re z_qm z*_rm), I = 0 : %.1e %.1e'%small(dev,dev2))
dev=dev2=0
for m in range(4):
    for s in (1,-1):
        for n in range(4):
            for k in range(4):
                if m in (n,k): continue
                P=(idx(m,s),2*n,2*n+1); Q=(idx(m,s),2*k,2*k+1)
                dev2=max(dev2,abs(I3(P,Q)-z[m,n].conj()*z[m,k]))
                if n==k: dev=max(dev,abs(II(P,P)-abs(z[m,n])**2-2*abs(z[n,m])**2))
print('Lambda^3, one pair + i: I = z*_mn z_mk , II diagonal = |z_mn|^2 + 2|z_nm|^2 : %.1e %.1e'%small(dev2,dev))
# control: SO(6,2) at c=1 in the charge basis
J=np.zeros((8,8)); 
for k in range(4): J[2*k,2*k+1]=1; J[2*k+1,2*k]=-1
B=e('ij,kl->ijkl',J,J)-e('ik,jl->ijkl',J,J)+e('il,jk->ijkl',J,J); U=np.zeros((8,8),complex)
for k in range(4): U[2*k,2*k:2*k+2]=[1,1j]; U[2*k+1,2*k:2*k+2]=[1,-1j]
U/=np.sqrt(2); Bc=e('ia,jb,kc,ld,abcd->ijkl',U.conj(),U,U,U,B); M1=U@U.T
rat=sorted({round(abs(Bc[2*m,2*m,2*n,2*n+1])/abs(M1[2*m,2*m+1]),6) for m in range(4) for n in range(4) if m!=n}); oth=round(abs(Bc).sum()-6*sum(abs(Bc[i,i,2*n,2*n+1]) for i in range(8) for n in range(4) if n!=i//2),9)
ok+=[rat==[1.0],abs(oth)<1e-8]; print('SO(6,2): |z_mn|/mu_m in the charge basis:',rat,' other components of A_2:',oth)
# identity in the lemma on U(0)+U(v)/2 (polynomial in x,y,w)
x_,y_,w_=rng.normal(size=(3,50)); c,d=1+x_,1+y_; L=(1+w_)**2*(1+2*w_*c*d+w_**2*(c*c+d*d-1))-(1+w_*c)**2*(1+w_*d)**2
dv=small(abs(L-x_*y_*(2*w_-2*w_**3*(3+x_+y_)-w_**4*(2+x_)*(2+y_))).max()); print('identity s^2 D - u^2 u\'^2 = xy[2w-2w^3(3+x+y)-w^4(2+x)(2+y)] : %.1e'%dv,' time %.2f s'%(time.time()-t0))
print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
