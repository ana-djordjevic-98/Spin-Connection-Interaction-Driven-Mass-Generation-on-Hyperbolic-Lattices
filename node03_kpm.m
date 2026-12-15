function [E,DOS,info] = node03_kpm(H,opts,indices)
%NODE03_KPM Batched Hermitian KPM with the original complex-phase estimator.
% This function requires only base MATLAB. Parallel processing is opt-in.
% opts: M,R,Npts,seed,batchSize,scaleMargin,xmax,useParallel,workers.
% Random draws follow rng(seed,'twister') in the original vector order.
start=tic;
if nargin<2, opts=struct(); end
M=option(opts,'M',1000); R=option(opts,'R',100);
Npts=option(opts,'Npts',6001); seed=option(opts,'seed',1);
B=option(opts,'batchSize',4); margin=option(opts,'scaleMargin',0.05);
xmax=option(opts,'xmax',0.98);
validateattributes(M,{'numeric'},{'scalar','integer','positive'});
validateattributes(R,{'numeric'},{'scalar','integer','positive'});
validateattributes(B,{'numeric'},{'scalar','integer','positive'});
validateattributes(Npts,{'numeric'},{'scalar','integer','>=',2});
validateattributes(seed,{'numeric'},{'scalar','integer','>=',0,'<=',2^32-1});
validateattributes(margin,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(xmax,{'numeric'},{'scalar','real','>',0,'<',1});
N=size(H,1);
if size(H,2)~=N || N==0 || any(~isfinite(nonzeros(H)))
    error('Node03:KPM','H must be a finite, nonempty square matrix.');
end
relativeDefect=norm(H-H','fro')/max(1,norm(H,'fro'));
if relativeDefect>1e-12, error('Node03:KPM','KPM requires a Hermitian Hamiltonian.'); end
% Only roundoff defects are removed, consistently with the exact eigensolver.
if nnz(H-H')>0, H=(H+H')/2; end
d=full(real(diag(H))); radius=full(sum(abs(H),2))-abs(d);
lower=min(d-radius); upper=max(d+radius);
b=lower/2+upper/2; halfwidth=upper/2-lower/2;
if halfwidth==0, a=max(1,abs(b)); else, a=(1+margin)*halfwidth; end
if ~isfinite(a) || a<=0, error('Node03:KPM','Invalid spectral scale.'); end
if nargin<3 || isempty(indices), indices=(1:N)'; end
indices=indices(:);
if any(~isfinite(indices)) || any(indices<1 | indices>N | indices~=fix(indices)) || ...
        numel(unique(indices))~=numel(indices)
    error('Node03:KPM','Projection must contain distinct matrix indices in 1..N.');
end
if xmax<1/(1+margin)
    warning('Node03:GridCrop','The energy grid may crop eigenvalues; increase xmax or scaleMargin.');
end
% Limit transient random-vector memory. Additional MATLAB overhead is excluded.
maxVectorGB=option(opts,'maxKpmGB',8);
validateattributes(maxVectorGB,{'numeric'},{'scalar','real','finite','positive'});
B=min([B,R,max(1,floor(maxVectorGB*1e9/(128*N)))]);
if 128*N>maxVectorGB*1e9
    error('Node03:Memory','Even a single KPM vector block exceeds maxKpmGB.');
end
oldRng=rng; restoreRng=onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(seed,'twister');
pool=[]; ownsPool=false; workers=1;
if option(opts,'useParallel',false)
    [pool,ownsPool]=start_pool(option(opts,'workers',6));
    if ~isempty(pool), workers=pool.NumWorkers; end
end
poolCleanup=onCleanup(@() close_pool(pool,ownsPool)); %#ok<NASGU>
% Treat maxKpmGB as a total numeric-array budget, including client and workers.
hbytes=whos('H'); hbytes=hbytes.bytes;
matrixCopies=1; vectorCopies=1;
if ~isempty(pool), matrixCopies=workers+1; vectorCopies=2*workers+1; end
remaining=maxVectorGB*1e9-matrixCopies*hbytes;
if remaining<128*N*vectorCopies && ~isempty(pool)
    close_pool(pool,ownsPool); pool=[]; ownsPool=false; workers=1;
    matrixCopies=1; vectorCopies=1; remaining=maxVectorGB*1e9-hbytes;
    warning('Node03:Parallel','Parallel arrays exceed maxKpmGB; using serial KPM.');
end
if remaining<128*N*vectorCopies
    error('Node03:Memory','Hamiltonian and one KPM vector block exceed maxKpmGB.');
end
B=min(B,floor(remaining/(128*N*vectorCopies)));
mu=zeros(M,1); k=1; momentClock=tic;
while k<=R
    % Generate samples on the client in global order, independent of workers.
    groups=cell(workers,1); jobs=cell(workers,1); count=0;
    for group=1:workers
        if k>R, break; end
        nvec=min(B,R-k+1);
        v=complex(zeros(N,nvec));
        phases=2*pi*rand(numel(indices),nvec);
        v(indices,:)=exp(1i*phases)/sqrt(numel(indices));
        count=count+1;
        if isempty(pool)
            groups{group}=node03_moments(H,v,M,a,b);
        else
            jobs{group}=parfeval(pool,@node03_moments,1,H,v,M,a,b);
        end
        k=k+nvec;
    end
    for group=1:count
        if ~isempty(pool), groups{group}=fetchOutputs(jobs{group}); end
        samples=groups{group};
        for column=1:size(samples,2), mu=mu+samples(:,column); end
    end
end
mu=mu/R; momentSeconds=toc(momentClock);
n=(0:M-1)'; theta=pi/(M+1);
kernel=((M-n+1).*cos(theta*n)+sin(theta*n)/tan(theta))/(M+1);
x=linspace(-xmax,xmax,Npts)'; next=zeros(Npts,1); nextNext=next;
for degree=M-1:-1:1
    current=2*x.*next-nextNext+2*kernel(degree+1)*mu(degree+1);
    nextNext=next; next=current;
end
polynomial=x.*next-nextNext+kernel(1)*mu(1);
DOS=polynomial./(pi*a*sqrt((1-x).*(1+x))); E=a*x+b;
info=struct('moments',mu,'a',a,'b',b,'bounds',[lower upper], ...
    'boundMethod','Gershgorin','scaleMargin',margin,'M',M,'R',R, ...
    'seed',seed,'randomStream','twister','batchSize',B,'workers',workers, ...
    'spmvPerVector',ceil((M-1)/2),'momentSeconds',momentSeconds, ...
    'totalSeconds',toc(start),'integralOnGrid',trapz(E,DOS),'basisCount',numel(indices), ...
    'estimatedArrayGB',(matrixCopies*hbytes+128*N*vectorCopies*B)/1e9);
end

function value=option(opts,name,default)
if isfield(opts,name), value=opts.(name); else, value=default; end
end

function [pool,ownsPool]=start_pool(count)
pool=[]; ownsPool=false;
try
    if exist('gcp','file')~=2 || ~license('test','Distrib_Computing_Toolbox')
        warning('Node03:Parallel','Parallel toolbox unavailable; using serial batched KPM.'); return;
    end
    existing=gcp('nocreate');
    if ~isempty(existing)
        warning('Node03:Parallel','An existing pool was left unchanged; using serial KPM.'); return;
    end
    cluster=parcluster('local');
    pool=parpool(cluster,min(count,cluster.NumWorkers)); ownsPool=true;
    future=parfevalOnAll(pool,@maxNumCompThreads,0,1); fetchOutputs(future);
catch problem
    close_pool(pool,ownsPool); pool=[]; ownsPool=false;
    warning('Node03:Parallel','Cannot start KPM workers (%s); using serial.',problem.message);
end
end

function close_pool(pool,ownsPool)
if ownsPool && ~isempty(pool) && isvalid(pool), delete(pool); end
end
