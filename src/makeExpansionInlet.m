function inlet = makeExpansionInlet(cfg)
%MAKEEXPANSIONINLET Dimensional perfect-gas freestream state.

gam = cfg.gas.gamma;
R = cfg.gas.R;
inlet.Mach = cfg.inlet.Mach;
inlet.p = cfg.inlet.p;
inlet.rho = cfg.inlet.rho;
inlet.T = inlet.p/(inlet.rho*R);
inlet.a = sqrt(gam*R*inlet.T);
inlet.V = inlet.Mach*inlet.a;
inlet.u = inlet.V;
inlet.v = 0;
inlet.flowAngle = 0;
end
