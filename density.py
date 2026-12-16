from native_kernel import load_kernel
from ctypes import CDLL,c_int,c_double
import numpy as np
from scipy import sparse,linalg
import numpy.ctypeslib as npct
from scipy.spatial import cKDTree
import heapq
from hypergraph import hypergraph,hopping

def eliminate(adj):
    nbr=[set(map(int,adj.indices[adj.indptr[i]:adj.indptr[i+1]])) for i in range(adj.shape[0])]
    n=len(nbr);heap=[(len(a),i) for i,a in enumerate(nbr)];heapq.heapify(heap)
    order=[];follow=[]
    while len(order)<n:
        degree,i=heapq.heappop(heap)
        if nbr[i] is None or len(nbr[i])!=degree:continue
        row=nbr[i];nbr[i]=None;order.append(i);follow.append(list(row))
        for j in row:
            nbr[j].update(row);nbr[j].discard(j);nbr[j].remove(i)
            heapq.heappush(heap,(len(nbr[j]),j))
    pos=np.argsort(order);follow=[sorted(pos[row]) for row in follow];ptr=np.cumsum([0]+[len(f) for f in follow]).astype('i')
    cols=np.concatenate(follow).astype('i')
    where=[dict(zip(row,range(ptr[i],ptr[i+1]))) for i,row in enumerate(follow)]
    pairs=[[where[j][l] for a,j in enumerate(row) for l in row[a+1:]] for row in follow]
    pp=np.cumsum([0]+[len(f) for f in pairs]).astype('i')
    pc=np.concatenate(pairs).astype('i')
    return np.array(order),ptr,cols,pp,pc

class Density:
    def __init__(self,p,g,mode):
        self.gr=hypergraph(p,3,g);self.h=hopping(self.gr,mode)
        self.order,self.ptr,self.cols,self.pp,self.pc=eliminate(self.gr.adjacency)
        ii=np.repeat(np.arange(len(self.order)),np.diff(self.ptr))
        self.base=np.asarray(self.h[self.order[ii],self.order[self.cols]]).ravel().astype(complex)
        self.n=len(self.order);self.m=len(self.cols);self.inv=np.argsort(self.order)
        z=self.gr.z;xy=lambda x:np.c_[x.real,x.imag]
        _,rot=cKDTree(xy(z)).query(xy(z*np.exp(2j*np.pi/p)))
        reps=np.arange(len(z));orb=[reps]
        for _ in range(p-1):orb.append(rot[orb[-1]])
        orb=np.array(orb);self.orb=orb[:,orb.min(axis=0)==reps];self.p=p
        self.sector=np.empty(len(z),int);self.sector[self.orb]=np.broadcast_to(np.arange(p)[:,None],self.orb.shape)
        self.kernel = load_kernel()
        f = self.kernel.trace
        ip=npct.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS'); cp=npct.ndpointer(dtype=np.complex128,flags='C_CONTIGUOUS'); dp=npct.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        f.argtypes=[c_int,c_int,ip,ip,ip,ip,cp,dp,dp,dp,c_int,c_double,dp];f.restype=c_int
        self.eval=f
        inertia = self.kernel.count
        inertia.argtypes=[c_int,c_int,ip,ip,ip,ip,cp,dp,c_double]
        inertia.restype=c_int
        self.cnt=inertia
        self.mu=0.0
    def quad0(self,low=1e-3,high=5.,nq=8):
        # Composite Gauss-Legendre integration of the imaginary-axis resolvent at T=0;
        # the final interval uses x=1/omega and extends to infinity.
        x,w=np.polynomial.legendre.leggauss(nq)
        bounds=[0]+list(np.geomspace(low,high,round(np.log(high/low)/np.log(4))+1))
        om=[];wt=[]
        for a,b in zip(bounds,bounds[1:]):
            om.extend((a+b)/2+(b-a)*x/2);wt.extend((b-a)*w/2)
        s=(1+x)/(2*high); om.extend(1/s);wt.extend(w/(2*high*s*s))
        self.omega=np.array(om);self.weights=np.array(wt)*2/np.pi
    def density(self,v,mu):
        out=np.empty(self.n)
        self.eval(self.n,self.m,self.ptr,self.cols,self.pp,self.pc,self.base,np.ascontiguousarray(v[self.order]),self.omega,self.weights,len(self.omega),mu,out)
        return 1+out[self.inv]
    def mu0(self,v,old):
        v=np.ascontiguousarray(v[self.order])
        n=self.n//2
        count=lambda e:self.cnt(self.n,self.m,self.ptr,self.cols,self.pp,self.pc,self.base,v,float(e))
        # Around a trial point find intervals containing both midgap edges.
        lo,hi=old-.5,old+.5
        while count(lo)>=n:lo-=.5
        while count(hi)<=n:hi+=.5
        lo1,hi1=lo,hi
        for _ in range(32):
            m=(lo1+hi1)/2
            if count(m)<n:lo1=m
            else:hi1=m
        lo2,hi2=lo1,hi
        for _ in range(32):
            m=(lo2+hi2)/2
            if count(m)<=n:lo2=m
            else:hi2=m
        return (hi1+lo2)/2,hi2-hi1
