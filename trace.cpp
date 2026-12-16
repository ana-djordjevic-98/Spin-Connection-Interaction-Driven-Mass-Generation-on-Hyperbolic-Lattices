#include <complex>
#include <vector>
#include <algorithm>
#include <cmath>
using C=std::complex<double>;
#ifdef _WIN32
#define CDW_EXPORT extern "C" __declspec(dllexport)
#else
#define CDW_EXPORT extern "C"
#endif
CDW_EXPORT int trace(int n, int m, const int* ptr,const int* col,const int* pairptr,const int* pair,
 const C* base,const double* onsite,const double* omega,const double* weight,int nw,double mu,double* result){
 std::vector<C> diag(n),up(m),lo(m),gu(m),gl(m),gd(n);
 std::fill(result,result+n,0.);
 for(int w=0;w<nw;++w){
  for(int i=0;i<n;++i)diag[i]=C(mu-onsite[i],omega[w]);
  for(int j=0;j<m;++j){up[j]=-base[j];lo[j]=-std::conj(base[j]);}
  for(int i=0;i<n;++i){
   int k=pairptr[i];
   for(int j=ptr[i];j<ptr[i+1];++j){up[j]/=diag[i];lo[j]/=diag[i];}
   for(int j=ptr[i];j<ptr[i+1];++j){
    C vl=lo[j]*diag[i],vu=up[j]*diag[i];diag[col[j]]-=vl*up[j];
    for(int l=j+1;l<ptr[i+1];++l){int ind=pair[k++]; up[ind]-=vl*up[l];lo[ind]-=vu*lo[l];}
   }
  }
  for(int i=n;i-->0;){
   int k=pairptr[i];
   for(int j=ptr[i];j<ptr[i+1];++j){gu[j]=-up[j]*gd[col[j]];gl[j]=-lo[j]*gd[col[j]];}
   for(int j=ptr[i];j<ptr[i+1];++j){
    for(int l=j+1;l<ptr[i+1];++l){
     int ind=pair[k++];gu[j]-=up[l]*gl[ind];gu[l]-=up[j]*gu[ind];
     gl[j]-=lo[l]*gu[ind];gl[l]-=lo[j]*gl[ind];
    }
   }
   gd[i]=1./diag[i];
   for(int j=ptr[i];j<ptr[i+1];++j)gd[i]-=up[j]*gl[j];
   result[i]+=weight[w]*gd[i].real();
  }
 }
 return 0;
}
// Number of one-spin eigenvalues below a test energy (Hermitian LDL inertia).
CDW_EXPORT int count(int n,int m,const int* ptr,const int* col,const int* pp,const int* pair,
 const C* base,const double* onsite,double energy){
 std::vector<double> d(n);std::vector<C> up(m);
 for(int i=0;i<n;i++)d[i]=onsite[i]-energy;
 std::copy(base,base+m,up.begin());int below=0;
 for(int i=0;i<n;++i){
  if(std::abs(d[i])<1e-13)d[i]=1e-13;
  if(d[i]<0)++below;
  int k=pp[i];
  for(int j=ptr[i];j<ptr[i+1];++j){
    double inv=1/d[i];C v=std::conj(up[j])*inv;
    d[col[j]]-=std::norm(up[j])*inv;
    for(int l=j+1;l<ptr[i+1];++l)up[pair[k++]]-=v*up[l];
  }
 }
 return below;
}
