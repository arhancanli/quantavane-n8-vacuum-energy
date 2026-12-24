"""EXACT, for all y >= 0 and all rho, chi (and for y = 0 with the modulus B): the shifts of the family satisfy the linear and the quadratic constraint, V = 0 and dV = 0."""
import sys,time; t0=time.time()
import numpy as np
from polyfam import *
from e7lib import *
ok=[]
def rep(name,good,info=''): ok.append(bool(good)); print('ok  ' if good else 'FAILED ',name,info)
for mode in ('family','y0'):
    set_mode(mode); print('all y, rho, chi' if mode=='family' else 'y = 0 with rho, c, B')
    A1,A2=shifts(); ks=list(A1); rep('entries are Gaussian integers',all(np.array_equal(v,np.round(v.real)+1j*np.round(v.imag)) for D in (A1,A2) for v in D.values()),'(%d monomials)'%len(ks))
    T={k:build(A1[k],A2[k]) for k in ks}; rep('linear constraint: X_(MNP) = 0, X_MN^M = 0',max(linear_defect(t) for t in T.values())==0)
    hi={k:theta(t)[0] for k,t in T.items()}; lo={k:theta(t)[1] for k,t in T.items()}; x=pmul({k:v.T for k,v in lo.items()},hi)
    rep('quadratic constraint: Theta^T Omega Theta = 0',len(x)>0 and padd(x,{k:v.T for k,v in x.items()},-1)=={},'(%d monomials before antisymmetrization)'%len(x))
    f={k:vec(A1[k],A2[k]) for k in ks}; rep('V = 0',pmul({k:(v*METRIC).conj() for k,v in f.items()},{k:v.T for k,v in f.items()})=={})
    # the variations have denominators that divide 42 and are multiples of 1/4 up to rounding, so they are multiples of 1/4 exactly
    d={k:vec(*variation(T[k])) for k in ks}; r=max(abs(4*v-np.round(4*v)).max() for v in d.values()); d={k:np.round(4*v)/4 for k,v in d.items()}
    g=pmul({k:v.conj() for k,v in d.items()},{k:(v*METRIC).T for k,v in f.items()}); rep('dV = 0, 70 components',r<1e-9 and pmap(g,np.real)=={},'(rounding %.0e)'%r)
    # control: with the opposite sign of A1 the quadratic constraint must fail
    T={k:build(-A1[k],A2[k]) for k in ks}; x=pmul({k:theta(t)[1].T for k,t in T.items()},{k:theta(t)[0] for k,t in T.items()}); rep('control: with -A1 the quadratic constraint is violated',padd(x,{k:v.T for k,v in x.items()},-1)!={})
    if mode=='family':
        at=lambda D,y,rho,chi:sum(a*np.prod([x**e for x,e in zip((np.sqrt(3+y*y),y,np.cosh(rho),np.sinh(rho),np.cos(chi),np.sin(chi)),k)]) for k,a in D.items())
        rk=[int(np.linalg.matrix_rank(np.concatenate([at(lo,*p),at(hi,*p)]),1e-9)) for p in ((0,0,0),(0,.4,1.),(.5,.4,1.),(1,.4,1.),(2,.4,1.))]; rep('dimension of the gauge algebra at y = 0, 0, 0.5, 1, 2 (floating point)',rk==[25,25,28,28,28],rk)
print('%.1f s'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
