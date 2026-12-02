function tests = run_tests
%RUN_TESTS MATLAB unit/smoke tests.
tests = functiontests(localfunctions);
end

function testPrandtlMeyerInverse(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
for M = [1.2 2 3 5]
    nu = prandtlMeyerFunction(M,1.4);
    verifyEqual(testCase,inversePrandtlMeyer(nu,1.4),M,'RelTol',1e-10)
end
end

function testExpansionTheoryReferenceCase(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
cfg = defaultExpansionComparisonConfig();
cfg.inlet.Mach = 3.0;
cfg.geometry.turnAngleDeg = 10.0;
inlet = makeExpansionInlet(cfg);
th = analyticalExpansionState(cfg,inlet);
verifyEqual(testCase,th.downstream.Mach,3.57828521284,'AbsTol',1e-10)
verifyEqual(testCase,th.ratios.p,0.431147525417,'AbsTol',1e-10)
verifyEqual(testCase,th.ratios.T,0.786334624663,'AbsTol',1e-10)
verifyEqual(testCase,th.ratios.rho,0.548300318839,'AbsTol',1e-10)
end

function testSpaceUniformAtZeroTurn(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
cfg = defaultExpansionComparisonConfig();
cfg.geometry.turnAngleDeg = 0;
cfg.geometry.length = 2;
cfg.geometry.cornerX = 0.5;
cfg.geometry.inletHeight = 1;
cfg.numerics.nEta = 31;
cfg.output.verbose = false;
sol = solveExpansionSpaceMarching(cfg);
verifyLessThan(testCase,max(abs(sol.Mach(:)-cfg.inlet.Mach)),1e-9)
end

function testTimeSolverPhysical(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
cfg = defaultExpansionComparisonConfig();
cfg.geometry.length = 2;
cfg.geometry.cornerX = 0.4;
cfg.geometry.inletHeight = 1;
cfg.geometry.turnAngleDeg = 5;
cfg.numerics.nEta = 31;
cfg.numerics.timeNX = 41;
cfg.numerics.timeMaximumIterations = 20;
cfg.numerics.timeMinimumIterations = 20;
cfg.output.verbose = false;
sol = solveExpansionTimeMarching(cfg);
verifyTrue(testCase,all(isfinite(sol.Mach(:))))
verifyGreaterThan(testCase,min(sol.p(:)),0)
end
