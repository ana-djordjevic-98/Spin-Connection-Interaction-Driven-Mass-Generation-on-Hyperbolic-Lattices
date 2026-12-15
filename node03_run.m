function result = node03_run(modelName,options)
%NODE03_RUN Optimized versions of the six original hyperbolic TB calculations.
% All files can be kept in one folder. No package folder or pool is required.
% Neighbor MAT: NN (site labels in col1, neighbors in cols2:q+1), g1.
% PositionData MAT: zu. g1 is read from Neighbor, with an old-file fallback.
% Example: r=node03_run('coulomb_spin',struct('V',1.9,'dataDir',pwd));
if nargin<1, modelName='free'; end
if nargin<2, options=struct(); end
cfg=defaults(lower(char(modelName)));
if ~isstruct(options) || numel(options)~=1, error('Node03:Options','Options must be a scalar struct.'); end
fields=fieldnames(options);
for k=1:numel(fields)
    f=fields{k};
    if ~isfield(cfg,f), error('Node03:Options','Unknown option %s.',f); end
    cfg.(f)=options.(f);
end
if ~strcmp(cfg.model,lower(char(modelName))), error('Node03:Options','Choose model with the first argument.'); end
validate_config(cfg);
if exist(cfg.outputDir,'dir')~=7, mkdir(cfg.outputDir); end
oldThreads=[];
if exist('maxNumCompThreads','file')==2 || exist('maxNumCompThreads','builtin')==5
    try, oldThreads=maxNumCompThreads(cfg.threads); catch, end
end
threadCleanup=onCleanup(@() restore_threads(oldThreads)); %#ok<NASGU>
total=tic;
fprintf('\nNode03: %s, {%d,%d}, g=%d\n',cfg.model,cfg.p,cfg.q,cfg.g);
model=load_model(cfg);
N=model.N;
fprintf('Loaded %d sites from %s\n',N,model.inputInfo.neighborFile);
if strncmp(cfg.model,'coulomb',7)
    fprintf('Generation labels g1: %s\n',model.inputInfo.g1Source);
end
[prefix,coupling]=result_prefix(cfg.model);
outputFile=fullfile(cfg.outputDir,result_filename(prefix,cfg,coupling));
isFree=any(strcmp(cfg.model,{'free','free_spin'}));
if isFree
    H=interleave(model.blocks,{});
    state=struct('converged',true,'iterations',0,'history',zeros(0,3), ...
        'info',struct(),'deltaAFM',NaN,'deltaCDW',NaN);
    if cfg.saveHamiltonian
        if numel(model.blocks)==1
            H0=H; config=cfg; %#ok<NASGU>
            save_data(fullfile(cfg.outputDir,result_filename('FreeTBHamiltonian',cfg,'')), ...
                struct('H0',H0,'config',config));
        else
            H0s=H; config=cfg; %#ok<NASGU>
            save_data(fullfile(cfg.outputDir,result_filename('FreeSpinTBHamiltonian',cfg,'')), ...
                struct('H0s',H0s,'config',config));
        end
    end
else
    checkpointFile=strrep(outputFile,'.mat','_checkpoint.mat');
    state=scf(model,cfg,checkpointFile);
    H=interleave(model.blocks,state.potentials);
    if strncmp(cfg.model,'coulomb',7), H=H-cfg.mu*speye(size(H,1)); end
end
[Egrid,DOS,kpmInfo]=node03_kpm(H,cfg,model.basisIndices);
result=struct('DOS',DOS,'Egrid',Egrid,'config',cfg,'converged',state.converged, ...
    'deltaAFM',state.deltaAFM,'deltaCDW',state.deltaCDW, ...
    'scfHistory',state.history,'scfInfo',state.info,'kpmInfo',kpmInfo, ...
    'bulkSites',model.bulkSites,'spatialSites',N,'inputInfo',model.inputInfo, ...
    'outputFile',outputFile,'elapsedSeconds',toc(total));
for f={'n_up','n_dn','deltaA','deltaB'}
    if isfield(state,f{1}), result.(f{1})=state.(f{1}); end
end
save_data(outputFile,result);
fprintf('DOS grid integral %.7g | %.2f s total\nSaved %s\n', ...
    kpmInfo.integralOnGrid,result.elapsedSeconds,outputFile);
if cfg.plot
    fig=figure; plot(Egrid,DOS,'LineWidth',1.2); grid on;
    xlabel('Energy'); ylabel('DOS per selected spin/site state');
    title(strrep(cfg.model,'_',' '));
    saveas(fig,strrep(outputFile,'.mat','.fig'));
end
end

function cfg=defaults(model)
cfg=struct('model',model,'p',10,'q',3,'g',4,'l',1,'t',1,'U',10,'V',1.9,'mu',0, ...
    'dataDir',pwd,'outputDir',pwd,'M',1000,'R',10,'Npts',6001,'seed',1, ...
    'batchSize',4,'scaleMargin',0.05,'xmax',0.98,'maxKpmGB',8, ...
    'bulkMode','all','bulkRadius',0.98,'bulkIndices',[], ...
    'alpha',0.4,'tol',1e-6,'maxIter',500,'initialSeed',1,'threads',12, ...
    'maxDenseGB',40,'plot',false,'saveHamiltonian',true,'checkpointEvery',20, ...
    'logEvery',20,'resume',false,'hamiltonianSource','auto', ...
    'hartreeNeighbors','same_generation','useParallel',false,'workers',6);
switch model
    case 'free'
        cfg.M=300; cfg.R=120; cfg.bulkMode='legacy_strip'; cfg.hamiltonianSource='rebuild';
    case 'free_spin'
        cfg.g=5; cfg.M=2000; cfg.R=150; cfg.hamiltonianSource='rebuild';
    case 'hubbard', cfg.hamiltonianSource='rebuild';
    case 'hubbard_spin', cfg.U=0.75; cfg.tol=1e-5;
    case {'coulomb','coulomb_spin'}
        cfg.alpha=1; cfg.tol=1e-3; cfg.maxIter=1000; cfg.R=100;
    otherwise, error('Node03:Model','Unknown model %s.',model);
end
end

function validate_config(c)
validateattributes([c.p c.q c.g c.M c.R c.Npts c.batchSize c.maxIter ...
    c.threads c.workers c.checkpointEvery c.logEvery],{'numeric'},{'integer','positive','finite'});
validateattributes(c.l,{'numeric'},{'scalar','real','finite','positive'});
validateattributes([c.t c.U c.V c.mu],{'numeric'},{'real','finite'});
validateattributes(c.alpha,{'numeric'},{'scalar','real','>',0,'<=',1});
validateattributes(c.tol,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(c.maxDenseGB,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(c.initialSeed,{'numeric'},{'scalar','integer','>=',0,'<=',2^32-1});
if ~any(strcmp(c.hamiltonianSource,{'auto','saved','rebuild'}))
    error('Node03:Options','hamiltonianSource must be auto, saved or rebuild.');
end
end

function model=load_model(cfg)
filename=sprintf('Neighbor_p%d_q%d_g%d.mat',cfg.p,cfg.q,cfg.g);
base=fileparts(mfilename('fullpath'));
dirs={cfg.dataDir,fullfile(cfg.dataDir,'data'),base,fullfile(base,'data')};
neighborFile='';
for k=1:numel(dirs)
    candidate=fullfile(dirs{k},filename);
    if exist(candidate,'file')==2, neighborFile=candidate; dataDir=dirs{k}; break; end
end
if isempty(neighborFile), error('Node03:Input','Cannot find %s. Put it beside the scripts or set dataDir.',filename); end
S=load(neighborFile);
if ~isfield(S,'NN'), error('Node03:Input','%s must contain NN.',neighborFile); end
NN=double(S.NN); N=size(NN,1);
if N==0 || size(NN,2)<cfg.q+1, error('Node03:Input','NN must have N rows and at least q+1 columns.'); end
% Column 1 is a site counter. It is never treated as a neighbor link.
neighbors=NN(:,2:cfg.q+1);
if any(~isfinite(neighbors(:))) || any(neighbors(:)<0 | neighbors(:)>N | neighbors(:)~=fix(neighbors(:)))
    error('Node03:Input','NN neighbor entries must be integers from 0 to N.');
end
source=repmat((1:N)',cfg.q,1); target=neighbors(:);
keep=target>0; source=source(keep); target=target(keep);
if any(source==target), error('Node03:Input','Self-neighbor entries are unsupported.'); end
A=spones(sparse(source,target,ones(numel(source),1),N,N));
if nnz(A-A')~=0, error('Node03:Input','Neighbor lists are not reciprocal.'); end
[i,j]=find(triu(A,1));
isFree=any(strcmp(cfg.model,{'free','free_spin'}));
isHubbard=strncmp(cfg.model,'hubbard',7);
isCoulomb=strncmp(cfg.model,'coulomb',7);
connection=any(strcmp(cfg.model,{'free_spin','hubbard_spin','coulomb_spin'}));
spinful=connection || isHubbard;
g1=[]; g1Source='not required';
if isfield(S,'g1'), g1=S.g1(:); g1Source='Neighbor'; end
clear S NN;
zu=[]; positionFile='';
names={sprintf('PositionData(l%.15g)_p%d_q%d_g%d.mat',cfg.l,cfg.p,cfg.q,cfg.g), ...
    sprintf('PositionData_p%d_q%d_g%d.mat',cfg.p,cfg.q,cfg.g)};
for k=1:numel(names)
    candidate=fullfile(dataDir,names{k});
    if exist(candidate,'file')==2, positionFile=candidate; break; end
end
if ~isempty(positionFile)
    P=load(positionFile);
    if isfield(P,'zu'), zu=P.zu(:); end
    % Read Neighbor's g1 first; allow older datasets where it lived elsewhere.
    if isempty(g1) && isfield(P,'g1'), g1=P.g1(:); g1Source='PositionData fallback'; end
    clear P;
end
if ~isempty(zu) && (numel(zu)~=N || any(~isfinite(zu)))
    error('Node03:Input','zu must contain exactly N finite coordinates.');
end
blocks={}; inputHamiltonian='';
if ~isFree && ~strcmp(cfg.hamiltonianSource,'rebuild')
    if connection, hp='FreeSpinTBHamiltonian'; variable='H0s'; else, hp='FreeTBHamiltonian'; variable='H0'; end
    hfile=fullfile(dataDir,result_filename(hp,cfg,''));
    if exist(hfile,'file')~=2
        old=sprintf('%s_p%d_q%d_g%d_l%d.mat',hp,cfg.p,cfg.q,cfg.g,cfg.l);
        hfile=fullfile(dataDir,old);
    end
    if exist(hfile,'file')==2
        P=load(hfile,variable);
        if ~isfield(P,variable), error('Node03:Input','%s must contain %s.',hfile,variable); end
        H=sparse(P.(variable)); clear P;
        if connection
            if ~isequal(size(H),[2*N 2*N]), error('Node03:Input','Saved H0s dimensions must be 2N by 2N.'); end
            if nnz(H(1:2:end,2:2:end)) || nnz(H(2:2:end,1:2:end))
                error('Node03:Input','Saved H0s contains spin mixing; cannot split spin blocks.');
            end
            blocks={H(1:2:end,1:2:end),H(2:2:end,2:2:end)};
        else
            if ~isequal(size(H),[N N]), error('Node03:Input','Saved H0 dimensions must be N by N.'); end
            blocks={H}; if spinful, blocks={H,H}; end
        end
        inputHamiltonian=hfile;
        fprintf('Using %s; its t and phases are already encoded.\n',hfile);
    elseif strcmp(cfg.hamiltonianSource,'saved')
        error('Node03:Input','Saved hopping file not found: %s.',hfile);
    end
end
if isempty(blocks)
    if connection
        if isempty(zu), error('Node03:Input','Spin hopping reconstruction requires zu in PositionData.'); end
        if any(abs(zu)>=cfg.l), error('Node03:Input','Spin hopping requires abs(zu)<l.'); end
        z=cfg.l^2-zu(i).*conj(zu(j)); phase=sqrt(z./conj(z));
        % Original phase and reciprocal spin phase, without changing the model.
        up=-cfg.t*phase; down=-cfg.t./phase;
        blocks={sparse([i;j],[j;i],[up;conj(up)],N,N), ...
            sparse([i;j],[j;i],[down;conj(down)],N,N)};
    else
        h=sparse([i;j],[j;i],-cfg.t*ones(2*numel(i),1),N,N);
        blocks={h}; if spinful, blocks={h,h}; end
    end
end
for k=1:numel(blocks)
    H=blocks{k}; defect=norm(H-H','fro');
    if any(~isfinite(nonzeros(H))) || defect>1e-12*max(1,norm(H,'fro'))
        error('Node03:Input','Hopping Hamiltonian must be finite and Hermitian.');
    end
    if defect>0, blocks{k}=(H+H')/2; end
end
colors=zeros(N,1); if ~isFree, colors=color_graph(neighbors); end
hartree=A;
if isCoulomb
    switch cfg.hartreeNeighbors
        case 'same_generation'
            if numel(g1)~=N || any(~isfinite(g1))
                error('Node03:Input','%s must contain g1 with N generation labels.',neighborFile);
            end
            same=g1(source)==g1(target);
            hartree=spones(sparse(source(same),target(same),ones(nnz(same),1),N,N));
        case 'all'
        otherwise, error('Node03:Options','hartreeNeighbors must be same_generation or all.');
    end
end
switch cfg.bulkMode
    case 'all', sites=(1:N)';
    case 'indices', sites=cfg.bulkIndices(:);
    case 'legacy_strip'
        if isempty(zu), error('Node03:Input','Strip projection requires zu in PositionData.'); end
        sites=find(abs(real(zu))<=cfg.bulkRadius);
    case 'disk'
        if isempty(zu), error('Node03:Input','Disk projection requires zu in PositionData.'); end
        sites=find(abs(zu)<=cfg.bulkRadius);
    otherwise, error('Node03:Options','bulkMode must be all, indices, disk or legacy_strip.');
end
if isempty(sites) || any(~isfinite(sites)) || any(sites<1 | sites>N | sites~=fix(sites)) || numel(unique(sites))~=numel(sites)
    error('Node03:Input','Selected spatial sites must be distinct indices from 1 to N.');
end
basis=sites;
if numel(blocks)==2, basis=reshape([2*sites-1,2*sites].',[],1); end
inputInfo=struct('neighborFile',neighborFile,'positionFile',positionFile, ...
    'g1Source',g1Source,'dataDirUsed',dataDir,'hamiltonianFile',inputHamiltonian, ...
    'neighborColumns',[2 cfg.q+1],'firstColumnUsedAsNeighbors',false);
model=struct('N',N,'blocks',{blocks},'colors',colors,'hartreeAdjacency',hartree, ...
    'bulkSites',sites,'basisIndices',basis,'inputInfo',inputInfo);
end

function color=color_graph(neighbors)
N=size(neighbors,1); color=zeros(N,1); queue=zeros(N,1);
for root=1:N
    if color(root)~=0, continue; end
    color(root)=1; queue(1)=root; head=1; tail=1;
    while head<=tail
        i=queue(head); head=head+1;
        for k=1:size(neighbors,2)
            j=neighbors(i,k); if j==0, continue; end
            if color(j)==0
                color(j)=-color(i); tail=tail+1; queue(tail)=j;
            elseif color(j)==color(i), error('Node03:Input','Interacting graph is not bipartite.'); end
        end
    end
end
end

function state=scf(model,cfg,checkpointFile)
N=model.N; a=model.colors; isA=a==1; isB=a==-1;
if ~any(isA) || ~any(isB), error('Node03:Input','Order parameters require both sublattices.'); end
hubbard=strncmp(cfg.model,'hubbard',7); history=zeros(cfg.maxIter,3);
oldRng=rng; restoreRng=onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(cfg.initialSeed,'twister');
if hubbard, density=[0.5+0.1*a+0.01*rand(N,1),0.5-0.1*a+0.01*rand(N,1)];
else, density=0.3*ones(N,1); end
firstIter=1; lastIter=0; converged=false; info=struct();
if cfg.resume && exist(checkpointFile,'file')==2
    S=load(checkpointFile,'checkpoint'); cp=S.checkpoint;
    required={'config','density','iter','history','converged','info','blocks','hartreeAdjacency','colors'};
    for k=1:numel(required)
        if ~isfield(cp,required{k})
            error('Node03:Checkpoint','Old or incomplete checkpoint. Run with resume=false to start a new calculation.');
        end
    end
    if ~same_restart_config(cfg,cp.config) || ~isequal(model.blocks,cp.blocks) || ...
            ~isequal(model.hartreeAdjacency,cp.hartreeAdjacency) || ~isequal(model.colors,cp.colors)
        error('Node03:Checkpoint','Checkpoint model or input data differ. Use resume=false or another outputDir.');
    end
    if cp.iter>cfg.maxIter, error('Node03:Checkpoint','maxIter is smaller than the checkpoint iteration.'); end
    density=cp.density; history(1:cp.iter,:)=cp.history;
    lastIter=cp.iter; firstIter=cp.iter+1; converged=cp.converged; info=cp.info;
    fprintf('Resuming after SCF iteration %d.\n',lastIter);
end
if converged, firstIter=cfg.maxIter+1; end
for iter=firstIter:cfg.maxIter
    clock=tic; potentials=make_potentials(density,model,cfg,hubbard);
    if hubbard, occupation=struct('mode','count','count',N);
    else, occupation=struct('mode','negative','mu',cfg.mu); end
    [local,info]=node03_density(model.blocks,potentials,occupation,cfg.maxDenseGB);
    if hubbard, candidate=local;
    else, candidate=abs(mean(local,2)-0.5); end % CDW convention per spin
    residual=max(abs(candidate(:)-density(:)));
    density=cfg.alpha*candidate+(1-cfg.alpha)*density;
    converged=residual<cfg.tol; history(iter,:)=[iter,residual,toc(clock)]; lastIter=iter;
    if iter==firstIter || mod(iter,cfg.logEvery)==0 || converged
        fprintf('SCF %4d | residual %.3e | %.2f s | eig workspace estimate %.2f GB\n', ...
            iter,residual,history(iter,3),info.estimatedDenseGB);
    end
    if info.partialFermiDegeneracy && iter==firstIter
        warning('Node03:Degeneracy','Partially occupied degenerate Fermi level: integer occupations depend on tie choice.');
    end
    if mod(iter,cfg.checkpointEvery)==0 || converged || iter==cfg.maxIter
        checkpoint=struct('config',cfg,'density',density,'iter',iter, ...
            'history',history(1:iter,:),'converged',converged,'info',info, ...
            'blocks',{model.blocks},'hartreeAdjacency',model.hartreeAdjacency,'colors',a);
        save_data(checkpointFile,struct('checkpoint',checkpoint));
    end
    if converged, break; end
end
if ~converged, warning('Node03:Convergence','SCF stopped after %d iterations without reaching tolerance.',lastIter); end
state=struct('converged',converged,'iterations',lastIter,'history',history(1:lastIter,:), ...
    'info',info,'potentials',{make_potentials(density,model,cfg,hubbard)},'deltaAFM',NaN,'deltaCDW',NaN);
if hubbard
    state.n_up=density(:,1); state.n_dn=density(:,2);
    state.deltaAFM=0.5*(mean(density(isA,1)-0.5)+mean(0.5-density(isA,2))+ ...
        mean(0.5-density(isB,1))+mean(density(isB,2)-0.5));
    fprintf('deltaAFM = %.9g\n',state.deltaAFM);
else
    state.deltaA=zeros(N,1); state.deltaA(isA)=density(isA);
    state.deltaB=zeros(N,1); state.deltaB(isB)=density(isB);
    state.deltaCDW=0.5*(mean(density(isA))+mean(density(isB)));
    fprintf('deltaCDW per spin = %.9g\n',state.deltaCDW);
end
end

function tf=same_restart_config(cfg,saved)
% Allow execution settings to change, while retaining the density model.
fields={'model','p','q','g','l','t','U','V','mu','alpha','tol','initialSeed', ...
    'hamiltonianSource','hartreeNeighbors'};
tf=true;
for k=1:numel(fields)
    if ~isequal(cfg.(fields{k}),saved.(fields{k})), tf=false; return; end
end
end

function p=make_potentials(density,model,cfg,hubbard)
if hubbard, p={cfg.U*(density(:,2)-0.5),cfg.U*(density(:,1)-0.5)};
else
    v=cfg.V*(model.hartreeAdjacency*(model.colors.*density));
    p=repmat({v},1,numel(model.blocks));
end
end

function H=interleave(blocks,potentials)
N=size(blocks{1},1);
if isempty(potentials), potentials=repmat({zeros(N,1)},1,numel(blocks)); end
if numel(blocks)==1, H=blocks{1}+spdiags(potentials{1},0,N,N); return; end
[i,j,v]=find(blocks{1}); [k,l,w]=find(blocks{2});
H=sparse([2*i-1;2*k],[2*j-1;2*l],[v;w],2*N,2*N);
d=zeros(2*N,1); d(1:2:end)=potentials{1}; d(2:2:end)=potentials{2};
H=H+spdiags(d,0,2*N,2*N);
end

function [prefix,coupling]=result_prefix(model)
coupling='';
switch model
    case 'free', prefix='FreeTBDOS';
    case 'free_spin', prefix='FreeSpinTBDOS';
    case 'hubbard', prefix='HubbardTBDOS'; coupling='U';
    case 'hubbard_spin', prefix='HubbardSpinTBDOS'; coupling='U';
    case 'coulomb', prefix='CoulumbTBDOS'; coupling='V';
    case 'coulomb_spin', prefix='CoulumbSpinTBDOS'; coupling='V';
end
end

function file=result_filename(prefix,cfg,coupling)
file=sprintf('%s_p%d_q%d_g%d_l%.15g',prefix,cfg.p,cfg.q,cfg.g,cfg.l);
if ~isempty(coupling), file=sprintf('%s_%s%.15g',file,coupling,cfg.(coupling)); end
file=[file '.mat'];
end

function save_data(file,data)
% MATLAB uses v7.3 for robust large-file storage; Octave uses its MAT writer.
tmp=[file '.tmp.mat'];
if exist('OCTAVE_VERSION','builtin')~=0, save(tmp,'-struct','data','-mat7-binary');
else, save(tmp,'-struct','data','-v7.3'); end
[ok,msg]=movefile(tmp,file,'f');
if ~ok, error('Node03:Save','Cannot save %s: %s',file,msg); end
end

function restore_threads(value)
if ~isempty(value), try, maxNumCompThreads(value); catch, end, end
end
