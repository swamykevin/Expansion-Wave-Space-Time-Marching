function T = runExpansionSweep(cfg)
%RUNEXPANSIONSWEEP Mach/turn-angle comparison for both numerical methods.

rows = struct([]);
k = 0;
caseNumber = 0;
numberOfCases = numel(cfg.sweep.MachList)* ...
    numel(cfg.sweep.expansionAngleListDeg);
for M1 = cfg.sweep.MachList(:).'
    for thetaDeg = cfg.sweep.expansionAngleListDeg(:).'
        caseNumber = caseNumber+1;
        fprintf('\nCase %d/%d | M_inf = %.2f | expansion angle = %.1f deg\n', ...
            caseNumber,numberOfCases,M1,thetaDeg)
        caseCfg = cfg;
        caseCfg.inlet.Mach = M1;
        caseCfg.geometry.turnAngleDeg = thetaDeg;
        inlet = makeExpansionInlet(caseCfg);
        theory = analyticalExpansionState(caseCfg,inlet);

        space = emptyMeasurement;
        time = emptyMeasurement;
        spaceStatus = "not run";
        timeStatus = "not run";

        if cfg.sweep.runSpace
            fprintf('  Space marching\n')
            try
                sol = solveExpansionSpaceMarching(caseCfg);
                space = measureExpansionSolution(sol,caseCfg);
                spaceStatus = "OK";
            catch ME
                spaceStatus = "FAILED: "+string(ME.message);
                warning('Space case M=%.2f theta=%.2f failed: %s', ...
                    M1,thetaDeg,ME.message)
            end
        end
        if cfg.sweep.runTime
            fprintf('  Pseudo-time marching\n')
            try
                sol = solveExpansionTimeMarching(caseCfg);
                time = measureExpansionSolution(sol,caseCfg);
                timeStatus = "OK";
            catch ME
                timeStatus = "FAILED: "+string(ME.message);
                warning('Time case M=%.2f theta=%.2f failed: %s', ...
                    M1,thetaDeg,ME.message)
            end
        end

        k = k+1;
        rows(k).M1 = M1;
        rows(k).expansionAngleDeg = thetaDeg;
        rows(k).M2Theory = theory.downstream.Mach;
        rows(k).M2Space = space.M2;
        rows(k).M2Time = time.M2;
        rows(k).p2p1Theory = theory.ratios.p;
        rows(k).p2p1Space = space.p2p1;
        rows(k).p2p1Time = time.p2p1;
        rows(k).T2T1Theory = theory.ratios.T;
        rows(k).T2T1Space = space.T2T1;
        rows(k).T2T1Time = time.T2T1;
        rows(k).rho2rho1Theory = theory.ratios.rho;
        rows(k).rho2rho1Space = space.rho2rho1;
        rows(k).rho2rho1Time = time.rho2rho1;
        rows(k).spaceStatus = spaceStatus;
        rows(k).timeStatus = timeStatus;
    end
end
T = struct2table(rows);
end

function m = emptyMeasurement
m.M2 = NaN;
m.p2p1 = NaN;
m.T2T1 = NaN;
m.rho2rho1 = NaN;
end
