function measured = measureExpansionSolution(sol,cfg)
%MEASUREEXPANSIONSOLUTION Average the uniform region behind the fan tail.

xFraction = (sol.X-cfg.geometry.cornerX)/ ...
    (cfg.geometry.length-cfg.geometry.cornerX);
etaPhysical = (sol.Y-sol.wallY)./sol.J;
mask = xFraction > 0.72 & etaPhysical > 0.01 & etaPhysical < 0.09;

if nnz(mask) < 8
    error('measureExpansionSolution:SmallSample', ...
        'The downstream sampling region contains too few grid points.')
end

fs = sol.freestream;
measured.M2 = mean(sol.Mach(mask),'omitnan');
measured.p2p1 = mean(sol.p(mask),'omitnan')/fs.p;
measured.T2T1 = mean(sol.T(mask),'omitnan')/fs.T;
measured.rho2rho1 = mean(sol.rho(mask),'omitnan')/fs.rho;
measured.flowAngleDeg = rad2deg(atan2( ...
    mean(sol.v(mask),'omitnan'),mean(sol.u(mask),'omitnan')));
measured.sampleMask = mask;
end
