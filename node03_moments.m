function mu = node03_moments(H,v,M,a,b)
%NODE03_MOMENTS Hermitian Chebyshev moments for a small block of vectors.
% Exact doubling identities reduce H applications to ceil((M-1)/2).
B=size(v,2); mu=zeros(M,B);
mu0=real(sum(conj(v).*v,1)); mu(1,:)=mu0;
if M==1, return; end
previous=v; current=(H*v-b*v)/a;
mu1=real(sum(conj(v).*current,1)); mu(2,:)=mu1;
steps=ceil((M-1)/2);
for n=1:steps
    if 2*n<M, mu(2*n+1,:)=2*real(sum(conj(current).*current,1))-mu0; end
    if n>1, mu(2*n,:)=2*real(sum(conj(previous).*current,1))-mu1; end
    if n<steps
        next=(2/a)*(H*current-b*current)-previous;
        previous=current; current=next;
    end
end
end
