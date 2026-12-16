from time import monotonic as tm
from density import Density
import numpy as np
from scipy.optimize import root as nonlin
from scipy.spatial import cKDTree
from scipy.sparse.linalg import LinearOperator,eigs
class Broken(Density):
    def __init__(self,step=1e-7):
        super().__init__(10,3,'geometric')
        self.rot=np.empty(self.n,int); self.rot[self.orb]=np.roll(self.orb,-5,axis=0)
        co=lambda z:np.c_[z.real,z.imag]
        d,self.mir=cKDTree(co(self.gr.z)).query(co(np.conj(self.gr.z)))
        assert d.max()<1e-8
        self.step=step
    def even(self,n):
        n=(n+n[self.rot])*.5
        return (n+n[self.mir])*.5
    def odd(self,n):
        return (n-n[self.rot])*.5
    def diag(self,v):
        mu,gap=self.mu0(v,self.mu)
        self.quad0(max(gap*.25,3e-9),8.,10)
        self.mu,self.v,self.gap=mu,v,gap
        return self.density(v,mu)
    def cont(self,V,n0,src=0,dx=None,eps=1e-10,method='anderson',maxiter=200):
        n=self.even(n0).copy(); start=tm();A=self.gr.adjacency
        drive=0 if src==0 else src*self.even(dx)
        c=0
        def res(x):
            nonlocal c
            c+=1
            pot=V*(A@self.even(x+drive));n1=self.even(self.diag(pot))
            return n1-x
        opt=dict(fatol=eps,maxiter=maxiter,line_search=None)
        if method=='anderson':opt['jac_options']=dict(alpha=.7,M=8,w0=.005)
        s=nonlin(res,n,method=method,options=opt)
        err=abs(res(s.x)).max();n=s.x
        rotational=np.empty(self.n); rotational[self.orb]=n[self.orb].mean(axis=0)
        print('normal',V,src,method,c,'err',err,'break',max(abs(n-rotational)),'gap',self.gap,'mu',self.mu,'stagger',n@self.gr.eta/self.n,'time',tm()-start,flush=True)
        if err>1e-7:raise RuntimeError(('convergence',err))
        return n
    def gain(self,V,n):
        self.diag(V*(self.gr.adjacency@n));A=self.gr.adjacency
        reps=self.orb[:5].reshape(-1)
        def pack(x):
            y=np.empty(self.n);y[reps]=x;y[self.rot[reps]]=-x
            return y
        eta=self.gr.eta[reps].astype(float)
        def mv(x):
            q=A@pack(x);s=self.step/np.max(abs(q));f=self.density(self.v+s*q,self.mu)
            return self.odd(f)[reps]*(V/s)
        op=LinearOperator((len(reps),)*2,matvec=mv,dtype=float)
        w,u=eigs(op,k=3,which='LR',v0=eta+.1*np.random.default_rng(34).normal(size=len(eta)),tol=6e-8,ncv=16)
        i=np.argsort(w.real)[::-1];ov=np.abs(eta@u[:,i])/np.sqrt(len(eta)); print('odd',V,w.real[i],ov,'step',self.step,flush=True)
        return w.real[i[0]]
