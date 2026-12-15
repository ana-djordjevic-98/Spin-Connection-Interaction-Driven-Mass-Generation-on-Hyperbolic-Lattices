% Run the Coulomb scans first, then run this script in the results folder.
% Edit these settings to match the simulations that were completed.
options = struct('p',10,'q',3,'g',4,'l',1);
options.values = [0.01, 0.05:0.05:2];
options.resultDir = pwd;
options.visible = 'on';   % Use 'off' for an unattended Windows session.
options.plot = true;
options.save = true;
comparison = node03_compare('cdw',options);
