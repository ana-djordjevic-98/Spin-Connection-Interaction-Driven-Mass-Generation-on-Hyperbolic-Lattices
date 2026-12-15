% Coulomb_SpinTB_KPM: optimized code for Node03 (Windows MATLAB).
% Keep this script and all node03_*.m helper files in the same folder.
% Put the MAT inputs in the Current Folder, beside these scripts, or in data/.
% Neighbor contains NN and g1. NN(:,1) is only the site counter.
% PositionData contains zu. Edit the parameters below, then press Run.
codeDir = fileparts(mfilename('fullpath'));
addpath(codeDir);

p = 12;
q = 3;
g = 4;
l = 1;
t = 1;
mu = 0;
M = 1000;
R = 100;
Npts = 6001;
seed = 1;
batchSize = 4;

for V=0.05:0.1:1.95

settings = struct('p',p,'q',q,'g',g,'l',l,'t',t, ...
    'M',M,'R',R,'Npts',Npts,'seed',seed,'batchSize',batchSize);
settings.dataDir = pwd;
settings.outputDir = pwd;   % Saves results beside the current input files.
settings.plot = false;     % Set true for an interactive DOS figure.
settings.threads = 12;     % Node03: 12 physical CPU cores.
settings.maxDenseGB = 40;  % Conservative limit for exact SCF eig workspace.
settings.maxKpmGB = 8;
settings.useParallel = false; % Base MATLAB works without a toolbox or pool.
settings.workers = 6;      % Used only if useParallel=true and toolbox exists.
settings.bulkMode = 'all';
settings.bulkRadius = 0.98;
settings.hamiltonianSource = 'rebuild';
settings.saveHamiltonian = true;
settings.tol = 0.001;
settings.maxIter = 1000;
settings.alpha = 1;
settings.checkpointEvery = 20;
settings.resume = false;   % Set true to resume THIS rebuilt version's checkpoint.
settings.V = V;
settings.mu = mu;
settings.hartreeNeighbors = 'same_generation';
% CDW uses the average occupation of the two spin states per site.

result = node03_run('coulomb_spin',settings);
DOS = result.DOS;
Egrid = result.Egrid;
deltaCDW = result.deltaCDW;
deltaA = result.deltaA;
deltaB = result.deltaB;
end