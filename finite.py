"""Cyclic resolution and fixed-particle charge response for a finite open patch."""
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import expit
from scipy.sparse.linalg import eigs, LinearOperator
from scipy.spatial import cKDTree
from time import monotonic as tm
from hypergraph import hypergraph,hopping
class Circular:
    def __init__(self,p,s,kind):
        g=hypergraph(p,3,s)
        co=np.c_[g.z.real,g.z.imag];zr=g.z*np.exp(2j*np.pi/p)
        d,rot=cKDTree(co).query(np.c_[zr.real,zr.imag])
        assert max(d)<1e-7
        used=set();orbs=[]
        for i in range(len(g.z)):
            if i in used:continue
            cyc=[i]
            for _ in range(p-1):cyc.append(rot[cyc[-1]])
            assert rot[cyc[-1]]==i
            used.update(cyc);orbs.append(cyc)
        orb=np.array(orbs).T
        assert len(used)==orb.size==len(g.z)
        self.p=p;self.r=orb.shape[1];self.eta=g.eta[orb[0]];self.orb=orb; self.g=g
        def diag_blocks(h):
            blocks=np.stack([h[orb[0]][:,rows].toarray() for rows in orb])
            return np.fft.ifft(blocks,axis=0)*p
        self.h=diag_blocks(hopping(g,kind))
        self.a=diag_blocks(g.adjacency)
        self.A0=self.a[0].real
        self.u0=None
    def solve(self,V,T,n0=None,tol=5e-12):
        p,r=self.p,self.r
        n=np.ones(r) if n0 is None else n0.copy()
        aa=np.arange(r)
        prev=[]; dif=[]
        for it in range(150):
            h=self.h.copy()
            pot=V*(self.A0@n)
            h[:,aa,aa]+=pot
            e,u=zip(*(eigh(q,driver='evd',check_finite=False) for q in h))
            e=np.array(e); u=np.array(u)
            sm=np.partition(e.ravel(),[p*r//2-1,p*r//2]);lo,hi=sm[p*r//2-1:p*r//2+1]
            mu=brentq(lambda x:np.sum(expit((x-e)/T))-(p*r//2),lo-40*T,hi+40*T,xtol=5e-15)
            f=expit((mu-e)/T)
            n1=np.einsum('kij,kj->i',abs(u)**2,f)*(2/p)
            res=n1-n
            error=np.max(abs(res))
            if error<tol:break
            prev.append(n.copy());dif.append(res)
            if len(prev)>6:prev.pop(0);dif.pop(0)
            R=np.array(dif); B=R@R.T; shift=max(1e-30,1e-12*np.trace(B))
            M=np.block([[B+shift*np.eye(len(B)),np.ones((len(B),1))],[np.ones((1,len(B))),np.zeros((1,1))]])
            try:
                w=np.linalg.solve(M,np.r_[np.zeros(len(B)),1])[:-1]
                step=w@(np.array(prev)+.65*R)-n
            except np.linalg.LinAlgError:step=.3*res
            if np.max(abs(step))>.2:step*=.2/np.max(abs(step))
            n+=step
        else: raise ValueError(('SCF failed',V,T,error,lo,hi))
        self.e,self.u,self.f,self.T,self.V=e,u,f,T,V
        return n,mu,hi-lo,it,error
    def feedback(self,l,nev=1):
        p,r=self.p,self.r; e=self.e;u=self.u; f=self.f; V=self.V;T=self.T
        terms=[]
        for k in range(p//2 if l==p//2 else p):
            k2=(k-l)%p
            for i in [np.flatnonzero(f[k]>1-1e-12),np.flatnonzero((f[k]<=1-1e-12)&(f[k]>=1e-12)),np.flatnonzero(f[k]<1e-12)]:
                if not len(i):continue
                for j in [np.flatnonzero(f[k2]>1-1e-12),np.flatnonzero((f[k2]<=1-1e-12)&(f[k2]>=1e-12)),np.flatnonzero(f[k2]<1e-12)]:
                    if not len(j):continue
                    fi,fj=f[k,i,None],f[k2,None,:][:,j]
                    if (np.all(fi>1-1e-12) and np.all(fj>1-1e-12)) or (np.all(fi<1e-12) and np.all(fj<1e-12)):continue
                    de=e[k,i,None]-e[k2,None,:][:,j]
                    L=np.zeros_like(de)
                    small=abs(de)<max(T*1e-7,1e-13)
                    np.divide(fj-fi,de,out=L,where=~small)
                    ff=(fi+fj)/2
                    L[small]=(ff*(1-ff)/T)[small]
                    t=u[k][:,i].copy(order='F');s=u[k2][:,j].copy(order='F')
                    terms.append((t,s,t.conj().T.copy(),s.conj().copy(),L))
        al=self.a[l]
        dt=(np.einsum('kir,kr->i',abs(u)**2,f*(1-f))/(p*T)) if l==0 else None
        def matvec(x):
            y=al@x
            z=np.zeros(r,complex)
            for t,s,th,sc,L in terms:
                m=th@(y[:,None]*s)
                z+=np.einsum('ij,ij->i',t@(m*L),sc)
            if l==p//2:z=z.real*(2/p)
            else:z/=p
            if l==0 and dt.sum()>1e-14:z-=dt*(dt@y)/dt.sum()
            return -2*V*z
        if l in (0,p//2):
            def realvec(x):return matvec(x).real
            op=LinearOperator((r,r),realvec,dtype=float)
        else:op=LinearOperator((r,r),matvec,dtype=complex)
        lam,vec=eigs(op,k=nev,which='LR',ncv=12 if nev==1 else max(15,2*nev+2),tol=2e-8,v0=(self.eta+.1*np.random.default_rng(42).normal(size=r)).astype(op.dtype))
        ix=np.argmax(lam.real);v=vec[:,ix]
        # The global staggered vector transforms as angular momentum p/2.
        staggered_overlap=abs(v@self.eta)/np.sqrt(r) if l==p//2 else 0.
        return lam[ix].real,staggered_overlap,v
if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--vs',nargs='+',type=float,required=True);ap.add_argument('--temp',type=float,default=.0001);ap.add_argument('--ls',nargs='+',type=int,default=[5]);ap.add_argument('--p',type=int,default=10);ap.add_argument('--s',type=int,default=3);ap.add_argument('--kind',default='geometric')
    ar=ap.parse_args()
    m=Circular(ar.p,ar.s,ar.kind);n0=None
    for V in ar.vs:
        t=tm()
        n0,mu,gap,it,err=m.solve(V,ar.temp,n0)
        print('scf',V,ar.temp,'mu',mu,'gap',gap,'it',it,'err',err,'time',tm()-t,flush=True)
        for l in ar.ls:
            t=tm();lam,st,_=m.feedback(l)
            print('resp',V,ar.temp,l,lam,st,'time',tm()-t,flush=True)
