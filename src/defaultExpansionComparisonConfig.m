function cfg = defaultExpansionComparisonConfig(userSettings)
%DEFAULTEXPANSIONCOMPARISONCONFIG Settings shared by both expansion solvers.

cfg = defaultConfig();

% Pseudo-time grid and convergence controls.
cfg.numerics.nEta = 61;
cfg.numerics.timeNX = 81;
cfg.numerics.timeCFL = 0.38;
cfg.numerics.timeMaximumIterations = 4500;
cfg.numerics.timeMinimumIterations = 300;
cfg.numerics.timeConvergenceTolerance = 5e-7;
cfg.numerics.timeResidualWindow = 20;
cfg.numerics.timeArtificialViscosityXi = 0.025;
cfg.numerics.timeArtificialViscosityEta = 0.025;

% Common parametric study.
cfg.sweep.MachList = [2.0 2.5 3.0 3.5 4.0];
cfg.sweep.expansionAngleListDeg = [4 8 12 16 20];
cfg.sweep.runSpace = true;
cfg.sweep.runTime = true;
cfg.representative.Mach = 3.0;
cfg.representative.angleDeg = 12.0;

cfg.output.verbose = true;
cfg.output.printEvery = 250;
cfg.output.figureVisibility = 'on';
cfg.output.saveResults = true;
cfg.output.outputDirectory = '';
cfg.output.fastMode = false;

if nargin >= 1 && ~isempty(userSettings)
    cfg = mergeStructures(cfg,userSettings);
end

assert(all(cfg.sweep.MachList > 1), ...
    'Prandtl-Meyer flow requires every upstream Mach number to exceed one.')
assert(all(cfg.sweep.expansionAngleListDeg >= 0), ...
    'Expansion angles must be nonnegative.')
end

function output = mergeStructures(output,override)
names = fieldnames(override);
for k = 1:numel(names)
    name = names{k};
    if isstruct(override.(name)) && isfield(output,name) && ...
            isstruct(output.(name))
        output.(name) = mergeStructures(output.(name),override.(name));
    else
        output.(name) = override.(name);
    end
end
end
