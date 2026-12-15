function out = node03_compare(mode,options)
%NODE03_COMPARE Postprocess results without requiring a toolbox or a pool.
% Canonical filenames preserve fractional U/V values. Original sprintf('%d')
% filenames are accepted as a fallback, with metadata checked when present.
% Set options.plot=false to calculate comparisons without opening figures.
if nargin < 2, options = struct(); end
opts = defaults(options);
switch lower(mode)
    case {'afm','cdw'}
        out = compare_order(lower(mode),opts);
    case 'delta'
        out = compare_delta(opts);
    case {'delta_generations','dos_generations'}
        out = compare_generations(lower(mode),opts);
    otherwise
        error('Node03:CompareMode','Unknown comparison mode: %s.',mode);
end
end

function opts = defaults(options)
opts = struct('p',10,'q',3,'g',4,'l',1,'resultDir',pwd, ...
    'visible','on','plot',true,'save',true,'values',[], ...
    'generations',[3,4,5,6]);
names = fieldnames(options);
for j = 1:numel(names)
    if ~isfield(opts,names{j})
        error('Node03:CompareOption','Unknown comparison option: %s.',names{j});
    end
    opts.(names{j}) = options.(names{j});
end
if ~exist(opts.resultDir,'dir')
    error('Node03:ResultDir','Result folder does not exist: %s.',opts.resultDir);
end
validateattributes([opts.p opts.q opts.g],{'numeric'},{'integer','positive','finite'});
validateattributes(opts.l,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(opts.generations,{'numeric'},{'vector','integer','positive','finite'});
if ~any(strcmp(opts.visible,{'on','off'}))
    error('Node03:Visibility','options.visible must be ''on'' or ''off''.');
end
end

function out = compare_order(mode,opts)
if strcmp(mode,'afm')
    prefixes = {'HubbardTBDOS','HubbardSpinTBDOS'};
    field = 'deltaAFM'; tag = 'U'; values = [0.01,0.5:0.5:10];
else
    prefixes = {'CoulumbTBDOS','CoulumbSpinTBDOS'};
    field = 'deltaCDW'; tag = 'V'; values = [0.01,0.1:0.1:2];
end
if ~isempty(opts.values), values = opts.values; end
validateattributes(values,{'numeric'},{'vector','real','finite','nonnegative'});
values = values(:);
if any(diff(values) <= 0)
    error('Node03:CouplingGrid','Couplings must be strictly increasing.');
end
orders = zeros(numel(values),2); files = cell(numel(values),2);
reference = cell(1,2);
for j = 1:numel(values)
    pair = cell(1,2);
    for s = 1:2
        filename = resolve_result(prefixes{s},opts,tag,values(j));
        data = load(filename);
        check_result(data,opts,filename,tag,values(j));
        if ~isfield(data,field)
            error('Node03:OrderMissing','%s is missing %s.',filename,field);
        end
        validateattributes(data.(field),{'numeric'},{'scalar','real','finite'});
        orders(j,s) = data.(field); files{j,s} = filename; pair{s} = data;
        if j == 1
            reference{s} = data;
        else
            compatible(reference{s},data,true,field);
        end
    end
    compatible(pair{1},pair{2},true,field);
end
out = struct('values',values,'withoutSpin',orders(:,1), ...
    'withSpin',orders(:,2),'files',{files},'options',opts);
out.(field) = orders;
outbase = fullfile(opts.resultDir,base_name(field,opts));
if opts.save, save([outbase '.mat'],'-struct','out','-v7'); end
if opts.plot
    fig = figure('Visible',opts.visible,'Color','w');
    ax = axes('Parent',fig); hold(ax,'on');
    a = plot(ax,values,orders(:,1),'LineWidth',2);
    b = plot(ax,values,orders(:,2),'LineWidth',2);
    xlabel(ax,tag); ylabel(ax,field,'Interpreter','none');
    %title(ax,[field '(' tag ')'],'Interpreter','none'); 
    grid(ax,'on');
    legend(ax,[a,b],{'Without spin connection','With spin connection'},'Location','best');
    fontsize(gca,20,'points');
    finish_figure(fig,outbase,opts);
end
end

function out = compare_delta(opts)
file0 = resolve_result('FreeTBDOS',opts,'',[]);
files = resolve_result('FreeSpinTBDOS',opts,'',[]);
A = load(file0); B = load(files);
check_result(A,opts,file0,'',[]); check_result(B,opts,files,'',[]);
compatible(A,B,true,'DOS');
[EA,DA] = dos_arrays(A,file0,'DOS'); [EB,DB] = dos_arrays(B,files,'DOS');
lo = max(EA(1),EB(1)); hi = min(EA(end),EB(end));
if lo >= hi, error('Node03:EnergyGrid','The DOS energy grids do not overlap.'); end
if isequal(EA,EB)
    Egrid = EA; DOSNoSpin = DA; DOSSpin = DB;
else
    Egrid = EA(EA >= lo & EA <= hi);
    if numel(Egrid) < 2
        Egrid = unique([EA(EA>=lo & EA<=hi); EB(EB>=lo & EB<=hi);lo;hi]);
    end
    DOSNoSpin = interp1(EA,DA,Egrid,'linear');
    DOSSpin = interp1(EB,DB,Egrid,'linear');
    warning('Node03:GridInterpolation', ...
        'DOS grids differ; linear interpolation is restricted to their common range [%.6g, %.6g].',lo,hi);
end
resolution_warning(A,B);
Delta = DOSSpin-DOSNoSpin;
out = struct('Egrid',Egrid,'Delta',Delta,'DOSNoSpin',DOSNoSpin, ...
    'DOSSpin',DOSSpin,'files',{{file0,files}},'options',opts);
if isfield(A,'config'), out.config = A.config; end
if isfield(A,'bulkSites'), out.bulkSites = A.bulkSites; end
if isfield(A,'spatialSites'), out.spatialSites = A.spatialSites; end
outbase = fullfile(opts.resultDir,base_name('DeltaDOSTB',opts));
if opts.save, save([outbase '.mat'],'-struct','out','-v7'); end
if opts.plot
    fig = figure('Visible',opts.visible,'Color','w'); ax = axes('Parent',fig);
    plot(ax,Egrid,Delta,'LineWidth',2); grid(ax,'off'); xlim(ax,[-3 3]);
    xlabel(ax,'Energy'); ylabel(ax,'\delta\rho=\rho_{sc}-\rho_0');
    %title(ax,sprintf('DOS difference, \{%d,%d\}, g=%d',opts.p,opts.q,opts.g));
    fontsize(gca,20,'points');
    finish_figure(fig,outbase,opts);
end
end

function out = compare_generations(mode,opts)
isDelta = strcmp(mode,'delta_generations');
ng = numel(opts.generations); ns = 2; if isDelta, ns = 1; end
curves = cell(ng,ns); names = cell(ng,ns); reference = cell(1,ns);
for s = 1:ns
    for j = 1:ng
        local = opts; local.g = opts.generations(j);
        if isDelta
            prefix = 'DeltaDOSTB'; field = 'Delta';
            label = sprintf('%d generations',local.g);
            legacyFig = [base_name(prefix,local) '.fig'];
        else
            field = 'DOS';
            if s == 1
                prefix = 'FreeTBDOS'; symbol = '\rho_0'; legacyPrefix = 'TB';
            else
                prefix = 'FreeSpinTBDOS'; symbol = '\rho_{sc}'; legacyPrefix = 'SpinTB';
            end
            label = sprintf('%s, %d generations',symbol,local.g);
            legacyFig = sprintf('%s_%d,%d_g%d_l%d_bulkDOS_KPM.fig', ...
                legacyPrefix,local.p,local.q,local.g,local.l);
        end
        matfile = fullfile(opts.resultDir,[base_name(prefix,local) '.mat']);
        if exist(matfile,'file')
            data = load(matfile); check_result(data,local,matfile,'',[]);
            if isDelta && ~isfield(data,'Egrid')
                freefile = fullfile(opts.resultDir,[base_name('FreeSpinTBDOS',local) '.mat']);
                if exist(freefile,'file')
                    free = load(freefile,'Egrid');
                    if isfield(free,'Egrid'), data.Egrid = free.Egrid; end
                    warning('Node03:LegacyDeltaGrid', ...
                        'Legacy delta file has no energy grid; using the spin DOS grid from %s.',freefile);
                end
            end
            [E,Y] = dos_arrays(data,matfile,field);
            source = matfile;
        else
            figfile = fullfile(opts.resultDir,[base_name(prefix,local) '.fig']);
            if ~exist(figfile,'file'), figfile = fullfile(opts.resultDir,legacyFig); end
            [E,Y] = legacy_curve(figfile);
            data = struct(); source = figfile;
        end
        if j == 1
            reference{s} = data;
        else
            compatible(reference{s},data,false,field);
        end
        if s == 2
            compatible(curves{j,1}.metadata,data,true,field);
        end
        curves{j,s} = struct('Egrid',E,'value',Y,'source',source,'metadata',data);
        names{j,s} = label;
    end
end
% Keep only comparison data, rather than embedding every input result.
for j = 1:numel(curves), curves{j} = rmfield(curves{j},'metadata'); end
out = struct('curves',{curves},'labels',{names},'options',opts);
if isDelta
    prefix = 'CombinedDeltaDOSTB'; description = 'DOS difference';
else
    prefix = 'CombinedTBDOS'; description = 'DOS';
end
outbase = fullfile(opts.resultDir,sprintf('%s_p%d_q%d_l%.15g',prefix,opts.p,opts.q,opts.l));
if opts.save, save([outbase '.mat'],'-struct','out','-v7'); end
if opts.plot
    fig = figure('Visible',opts.visible,'Color','w'); ax = axes('Parent',fig);
    hold(ax,'on'); colors = lines(ng); handles = cell(ng,ns);
    for s = 1:ns
        for j = 1:ng
            curve = curves{j,s}; style = '-';
            if ~isDelta && s == 1, style = '--'; end
            handles{j,s} = plot(ax,curve.Egrid,curve.value,'LineWidth',2, ...
                'Color',colors(j,:),'LineStyle',style);
        end
    end
    legend(ax,[handles{:}],names(:),'Location','best','Interpreter','tex');
    xlabel(ax,'Energy'); ylabel(ax,'\rho(E)'); grid(ax,'off'); xlim(ax,[-3 3]);
    if isDelta, ylabel(ax,'\delta\rho=\rho_{sc}-\rho_0'); end
    %title(ax,sprintf('%s, {%d,%d}, g=%d-%d',description,opts.p,opts.q, ...
        %min(opts.generations),max(opts.generations)));
    fontsize(gca,20,'points');
    finish_figure(fig,outbase,opts);
end
end

function filename = resolve_result(prefix,opts,tag,value)
stem = base_name(prefix,opts);
if ~isempty(tag), stem = sprintf('%s_%s%.15g',stem,tag,value); end
filename = fullfile(opts.resultDir,[stem '.mat']);
if exist(filename,'file'), return; end
if ~isempty(tag)
    legacy = fullfile(opts.resultDir,sprintf('%s_%s%d.mat',base_name(prefix,opts),tag,value));
    if exist(legacy,'file')
        filename = legacy;
        warning('Node03:LegacyFilename','Using original filename: %s.',legacy);
        return;
    end
end
error('Node03:ResultMissing', ...
    'Result not found: %s. Complete this calculation or edit the settings at the top of the script.',filename);
end

function stem = base_name(prefix,opts)
stem = sprintf('%s_p%d_q%d_g%d_l%.15g',prefix,opts.p,opts.q,opts.g,opts.l);
end

function check_result(data,opts,filename,tag,value)
if isfield(data,'converged') && ~all(data.converged(:))
    error('Node03:Unconverged','SCF did not converge in %s; rerun it before comparison.',filename);
end
if ~isfield(data,'config')
    warning('Node03:LegacyMetadata', ...
        'No configuration metadata in %s; lattice parameters, projection and SCF convergence cannot be fully verified.',filename);
    return;
end
if (isfield(data,'DOS') || isfield(data,'Delta')) && ...
        (~isfield(data,'bulkSites') || ~isfield(data,'spatialSites'))
    warning('Node03:ProjectionUnknown', ...
        'Projection indices are missing from %s; the spatial DOS projection cannot be fully verified.',filename);
end
fields = {'p','q','g','l'};
for j = 1:numel(fields)
    name = fields{j};
    if isfield(data.config,name) && ~equal_number(data.config.(name),opts.(name))
        error('Node03:ParameterMismatch','%s contains a different %s.',filename,name);
    end
end
if ~isempty(tag) && isfield(data.config,tag) && ~equal_number(data.config.(tag),value)
    error('Node03:CouplingMismatch','%s does not contain the requested %s=%.15g.',filename,tag,value);
end
end

function compatible(A,B,sameGeneration,quantity)
if sameGeneration
    for f = {'spatialSites','bulkSites'}
        field = f{1};
        if isfield(A,field) && isfield(B,field)
            valuesA = A.(field); valuesB = B.(field);
            if ~isequal(sort(valuesA(:)),sort(valuesB(:)))
                error('Node03:ProjectionMismatch', ...
                    '%s results use different spatial projections. Rerun them with identical bulk settings.',quantity);
            end
        end
    end
end
if isfield(A,'config') && isfield(B,'config')
    fields = {'p','q','l','t','bulkMode','bulkRadius'};
    if sameGeneration, fields{end+1} = 'g'; end
    for j = 1:numel(fields)
        field = fields{j};
        if isfield(A.config,field) && isfield(B.config,field) && ...
                ~isequal(A.config.(field),B.config.(field))
            error('Node03:MetadataMismatch','Comparison configurations differ in %s.',field);
        end
    end
end
end

function yes = equal_number(a,b)
yes = isnumeric(a) && isscalar(a) && isfinite(a) && ...
    abs(a-b) <= 1e-12*max([1,abs(a),abs(b)]);
end

function [E,Y] = dos_arrays(data,filename,field)
if ~isfield(data,'Egrid') || ~isfield(data,field)
    error('Node03:SpectralData','%s must contain Egrid and %s.',filename,field);
end
E = data.Egrid(:); values = data.(field); Y = values(:);
if ~isnumeric(E) || ~isnumeric(Y) || ~isreal(E) || ~isreal(Y) || ...
        numel(E) < 2 || numel(E) ~= numel(Y) || ...
        any(~isfinite(E)) || any(~isfinite(Y)) || any(diff(E) <= 0)
    error('Node03:SpectralData','Invalid spectrum in %s: require finite matching vectors and an increasing Egrid.',filename);
end
end

function resolution_warning(A,B)
if isfield(A,'kpmInfo') && isfield(B,'kpmInfo') && ...
        isfield(A.kpmInfo,'a') && isfield(B.kpmInfo,'a') && ...
        isfield(A.kpmInfo,'M') && isfield(B.kpmInfo,'M')
    resolutions = [A.kpmInfo.a/A.kpmInfo.M,B.kpmInfo.a/B.kpmInfo.M];
    if abs(diff(resolutions)) > 0.05*max(resolutions)
        warning('Node03:ResolutionMismatch', ...
            'KPM broadening scales a/M differ (%.4g vs %.4g); fine DOS differences include unequal smoothing.',resolutions(1),resolutions(2));
    end
end
end

function [E,Y] = legacy_curve(filename)
if ~exist(filename,'file')
    error('Node03:ResultMissing','Neither a MAT result nor a saved figure was found: %s.',filename);
end
warning('Node03:LegacyFigure', ...
    'Reading %s; saved figures do not verify DOS normalization or projection.',filename);
source = openfig(filename,'new','invisible');
cleanup = onCleanup(@() close(source)); %#ok<NASGU>
axesList = findobj(source,'Type','axes'); candidates = [];
for j = 1:numel(axesList)
    if strcmp(get(axesList(j),'Tag'),'legend'), continue; end
    linesInAxes = findobj(axesList(j),'Type','line');
    for k = 1:numel(linesInAxes)
        x = get(linesInAxes(k),'XData'); y = get(linesInAxes(k),'YData');
        if numel(x) >= 2 && numel(x) == numel(y)
            if isempty(candidates), candidates = linesInAxes(k);
            else, candidates(end+1) = linesInAxes(k); end %#ok<AGROW>
        end
    end
end
if numel(candidates) ~= 1
    error('Node03:AmbiguousFigure', ...
        '%s contains %d data curves. Use the MAT results or a figure containing exactly one curve.',filename,numel(candidates));
end
data = struct('Egrid',get(candidates(1),'XData'),'DOS',get(candidates(1),'YData'));
[E,Y] = dos_arrays(data,filename,'DOS');
end

function finish_figure(fig,outbase,opts)
if opts.save
    savefig(fig,[outbase '.fig']);
    print(fig,[outbase '.png'],'-dpng','-r150');
end
if strcmp(opts.visible,'off'), close(fig); end
end
