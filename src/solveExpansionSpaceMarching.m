function sol = solveExpansionSpaceMarching(cfg)
%SOLVEEXPANSIONSPACEMARCHING Named entry point for steady x marching.

raw = solvePrandtlMeyer(cfg);
sol = raw;
sol.method = 'Space marching';
sol.Minf = cfg.inlet.Mach;
sol.thetaDeg = cfg.geometry.turnAngleDeg;
sol.X = raw.grid.X;
sol.Y = raw.grid.Y;
sol.J = repmat(raw.grid.Y(end,:)-raw.grid.Y(1,:), ...
    size(raw.grid.Y,1),1);
sol.wallY = repmat(raw.grid.wallY,size(raw.grid.Y,1),1);
sol.Mach = raw.flow.Mach;
sol.rho = raw.flow.rho;
sol.u = raw.flow.u;
sol.v = raw.flow.v;
sol.p = raw.flow.p;
sol.T = raw.flow.T;
sol.freestream = raw.inlet;
sol.diagnostics.coordinate = raw.diagnostics.x(:);
sol.diagnostics.coordinateName = 'x';
sol.diagnostics.normalizedChange = ...
    raw.diagnostics.normalizedStationChange;
sol.residualHistory = max(sol.diagnostics.normalizedChange,[],1).';
sol.continuityResidualHistory = sol.diagnostics.normalizedChange(1,:).';
sol.xMomentumResidualHistory = sol.diagnostics.normalizedChange(2,:).';
sol.yMomentumResidualHistory = sol.diagnostics.normalizedChange(3,:).';
sol.energyResidualHistory = sol.diagnostics.normalizedChange(4,:).';
sol.iterations = raw.summary.numberOfMarchingSteps;
sol.finalResidual = sol.residualHistory(end);
sol.converged = true;
sol.stable = true;
sol.failureMessage = '';
end
