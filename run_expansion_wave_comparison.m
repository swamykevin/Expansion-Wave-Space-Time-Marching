function study = run_expansion_wave_comparison(userSettings)
%RUN_EXPANSION_WAVE_COMPARISON Compare x- and pseudo-time-marching methods.

if nargin < 1
    userSettings = struct;
end
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'))
cfg = defaultExpansionComparisonConfig(userSettings);
if isempty(cfg.output.outputDirectory)
    cfg.output.outputDirectory = fullfile(root,'results');
end
if cfg.output.fastMode
    cfg.numerics.nEta = min(cfg.numerics.nEta,41);
    cfg.numerics.timeNX = min(cfg.numerics.timeNX,61);
    cfg.numerics.timeMaximumIterations = ...
        min(cfg.numerics.timeMaximumIterations,1500);
    cfg.numerics.timeMinimumIterations = ...
        min(cfg.numerics.timeMinimumIterations,150);
    cfg.numerics.timeConvergenceTolerance = ...
        max(cfg.numerics.timeConvergenceTolerance,1e-5);
end

fprintf('\nPrandtl-Meyer expansion comparison: space vs pseudo-time marching\n')
fprintf('Mach numbers       :'); fprintf(' %.1f',cfg.sweep.MachList); fprintf('\n')
fprintf('Angles (deg)       :'); fprintf(' %.1f', ...
    cfg.sweep.expansionAngleListDeg); fprintf('\n')
fprintf('Progress interval  : every %d steps/iterations\n',cfg.output.printEvery)
T = runExpansionSweep(cfg);

repCfg = cfg;
repCfg.inlet.Mach = cfg.representative.Mach;
repCfg.geometry.turnAngleDeg = cfg.representative.angleDeg;
spaceRepresentative = solveExpansionSpaceMarching(repCfg);
timeRepresentative = solveExpansionTimeMarching(repCfg);
spaceRepresentative.measured = measureExpansionSolution(spaceRepresentative,repCfg);
timeRepresentative.measured = measureExpansionSolution(timeRepresentative,repCfg);
inlet = makeExpansionInlet(repCfg);
theoryRepresentative = analyticalExpansionState(repCfg,inlet);

figures = plotExpansionComparisons( ...
    T,spaceRepresentative,timeRepresentative,cfg);
study.settings = cfg;
study.table = T;
study.representative.space = spaceRepresentative;
study.representative.time = timeRepresentative;
study.representative.theory = theoryRepresentative;
study.figures = figures;

if cfg.output.saveResults
    out = cfg.output.outputDirectory;
    if ~exist(out,'dir'); mkdir(out); end
    writetable(T,fullfile(out,'expansion_wave_comparison.csv'))
    savedStudy = study;
    savedStudy.figures = gobjects(0);
    save(fullfile(out,'expansion_wave_comparison.mat'),'savedStudy','-v7.3')
    for k = 1:numel(figures)
        if isgraphics(figures(k))
            exportgraphics(figures(k),fullfile(out, ...
                sprintf('expansion_comparison_%02d.png',k)),'Resolution',220)
        end
    end
end
end
