"""EXACT, for all y, rho, chi (and for y = 0 with B): the masses of the family, from the mass matrices of the four spins in the 56-dimensional formalism.
Usage: exact2.py            everything
       exact2.py SPIN [y0]  one spin (3/2, 1, 1/2, 0), all y or y = 0 with B
In the raw matrices the goldstini have four times the squared mass of their gravitino, the Goldstone bosons are massless, and the vector matrix has 28 more zeros (dual vectors).
Unit: M^2 of the lightest gravitino at rho = 0."""
import sys,time; t0=time.time()
import numpy as np
from polyfam import *
from e7lib import *
def matrices(sp,A1,A2):
    if sp=='3/2': return pmul({k:v.conj().T for k,v in A1.items()},A1),list(W8),1
    if sp=='1/2':                                                # epsilon_{ijkpqr[lm} A_{n]}^{pqr} on ordered triples
        G=np.zeros((56*56,448))
        for t,p in I3.items():
            for r,q in I3.items():
                if set(t)&set(r): continue
                l,m=[x for x in range(8) if x not in t+r]; e=sgn(t+r+(l,m))
                for n in range(8):
                    if n not in (l,m): G[56*p+I3[tuple(sorted((l,m,n)))],56*n+q]+=e*sgn((l,m,n))
        F={k:(G@v.reshape(-1)).reshape(56,56) for k,v in A2.items()}; return pmul(F,{k:v.conj().T for k,v in F.items()}),[W8[list(t)].sum(0) for t in P3],1
    if sp=='1':                                                  # trace of the squares of the non-compact parts
        N={}
        for k in A1: L,up,low=build(A1[k],A2[k]); N[k]=np.concatenate([np.concatenate([low.conj()@FORM.T,up.conj()@FORM.T],1),np.concatenate([up@FORM.T,low@FORM.T],1)])
        w=[W8[list(t)].sum(0) for t in P2]; return pmul({k:v.conj() for k,v in N.items()},{k:v.T for k,v in N.items()}),[-x for x in w]+w,48
    d={k:vec(*variation(build(A1[k],A2[k]))) for k in A1}; e={k:vec(*variation(build(-.75*A1[k],.25*A2[k]))) for k in A1}
    r=max(abs(16*v-np.round(16*v)).max() for D in (d,e) for v in D.values()); assert r<1e-9; d,e=[{k:np.round(16*v)/16 for k,v in D.items()} for D in (d,e)]    # denominators divide 168
    x=pmap(pmul({k:v.conj() for k,v in d.items()},{k:v.T for k,v in e.items()}),np.real); h=pmap(pmul({k:v.conj() for k,v in d.items()},{k:(v*METRIC).T for k,v in d.items()}),np.real)
    return padd(padd(h,h),padd(x,pmap(x,np.transpose))),[W8[list(t)].sum(0) for t in P4 if 0 in t for _ in (0,1)],4
def expected(sp,charges):
    if sp=='3/2': return spectrum(sp)
    if sp=='1/2': return merge(spectrum(sp),spectrum('3/2',4))
    zero={}
    if sp=='1':
        for q in charges: zero.setdefault(sector(q),Counter())[()]+=1
        return merge(spectrum(sp),{q:Counter({():c[()]//2}) for q,c in zero.items()})
    return merge(spectrum(sp),eaten(False))
jobs=[(sys.argv[1],'y0' if 'y0' in sys.argv[2:] else 'family')] if len(sys.argv)>1 else [(sp,mode) for mode in ('family','y0') for sp in ('3/2','1','1/2','0')]
ok=[]
M,_,fac=matrices('0',{K():np.eye(8,dtype=complex)},{K():np.zeros((8,56),complex)}) if ('0','family') in jobs else ({K():-8*np.eye(70)},0,4)
ok.append(np.array_equal(M[K()],-2*fac*np.eye(70))); print('normalization of the scalars at the SO(8) vacuum, m^2 = -2 m_gravitino^2 for all 70:',ok[-1])
for sp,mode in jobs:
    set_mode(mode); M,ch,fac=matrices(sp,*shifts()); good,n=check_spectrum(M,ch,expected(sp,ch),fac); ok.append(good)
    print('ok ' if good else 'FAILED','spin',sp,'y = 0 with rho, c, B' if mode=='y0' else 'all y, rho, chi',': %d x %d matrix, %d charge sectors, all eigenvalues as in the table'%(len(ch),len(ch),n))
print('%.1f s'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
