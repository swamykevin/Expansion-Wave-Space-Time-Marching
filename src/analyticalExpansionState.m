function theory = analyticalExpansionState(configuration, inlet)
%ANALYTICALEXPANSIONSTATE Exact isentropic state after the corner.

gamma = configuration.gas.gamma;
turnAngle = deg2rad(configuration.geometry.turnAngleDeg);

nu1 = prandtlMeyerFunction(inlet.Mach,gamma);
nu2 = nu1 + turnAngle;
Mach2 = inversePrandtlMeyer(nu2,gamma);

temperatureRatio = ...
    (1 + 0.5*(gamma-1)*inlet.Mach^2) / ...
    (1 + 0.5*(gamma-1)*Mach2^2);
pressureRatio = temperatureRatio^(gamma/(gamma-1));
densityRatio = pressureRatio/temperatureRatio;

downstream.T = inlet.T*temperatureRatio;
downstream.p = inlet.p*pressureRatio;
downstream.rho = inlet.rho*densityRatio;
downstream.Mach = Mach2;
downstream.flowAngle = -turnAngle;
downstream.a = sqrt(gamma*configuration.gas.R*downstream.T);
downstream.V = downstream.Mach*downstream.a;
downstream.u = downstream.V*cos(downstream.flowAngle);
downstream.v = downstream.V*sin(downstream.flowAngle);

theory.nu1 = nu1;
theory.nu2 = nu2;
theory.turnAngle = turnAngle;
theory.downstream = downstream;
theory.ratios.Mach = Mach2/inlet.Mach;
theory.ratios.p = pressureRatio;
theory.ratios.rho = densityRatio;
theory.ratios.T = temperatureRatio;
theory.ratios.V = downstream.V/inlet.V;
end
