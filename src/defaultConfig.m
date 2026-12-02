function configuration = defaultConfig()
%DEFAULTCONFIG Default settings for the expansion-wave solver.

configuration.gas.gamma = 1.4;
configuration.gas.R = 287.0;                         % J/(kg K)

configuration.inlet.Mach = 2.0;
configuration.inlet.p = 1.01e5;                      % Pa
configuration.inlet.rho = 1.23;                      % kg/m^3

configuration.geometry.turnAngleDeg = 5.352;         % degrees
configuration.geometry.cornerX = 10.0;               % m
configuration.geometry.inletHeight = 40.0;           % m
configuration.geometry.length = 65.0;                % m

configuration.numerics.nEta = 101;
configuration.numerics.CFL = 0.20;
configuration.numerics.artificialViscosity = 0.60;
configuration.numerics.maxSteps = 100000;
configuration.numerics.minimumMach = 1.0001;

configuration.output.verbose = true;
configuration.output.printEvery = 100;
end
