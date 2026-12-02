function sol = solveExpansionTimeMarching(cfg)
%SOLVEEXPANSIONTIMEMARCHING Relax the mapped Euler equations in pseudo-time.

gam = cfg.gas.gamma;
R = cfg.gas.R;
nx = cfg.numerics.timeNX;
ny = cfg.numerics.nEta;
inlet = makeExpansionInlet(cfg);

rhoInf = inlet.rho;
pInf = inlet.p;
uInf = inlet.u;
vInf = inlet.v;
EInf = pInf/(gam-1)+0.5*rhoInf*(uInf^2+vInf^2);
UInf = reshape([rhoInf,rhoInf*uInf,rhoInf*vInf,EInf],1,1,4);

[xi,eta,X,Y,J,yXi,wallY,wallSlope,dxi,deta] = ...
    mappedGrid(cfg,nx,ny);
J3 = repmat(J,1,1,4);
yXi3 = repmat(yXi,1,1,4);
U = repmat(UInf,ny,nx,1);
U = applyTimeBoundaries(U,UInf,wallSlope,gam);
Q = U.*J3;

nMax = cfg.numerics.timeMaximumIterations;
Rall = nan(4,nMax);
dtHistory = nan(nMax,1);
converged = false;
stable = true;
failureMessage = '';
pseudoTime = 0;

for iteration = 1:nMax
    U = Q./J3;
    [rho,u,v,p,a,F,G,isPhysical] = primitiveAndFlux(U,gam);
    if ~isPhysical
        stable = false;
        failureMessage = 'Non-physical state before the predictor step.';
        break
    end

    metricEta = sqrt(1+yXi.^2);
    lambdaXi = abs(u)+a;
    lambdaEta = (abs(v-yXi.*u)+a.*metricEta)./J;
    dt = cfg.numerics.timeCFL/max(lambdaXi/dxi+lambdaEta/deta,[],'all');

    Fhat = J3.*F;
    Ghat = G-yXi3.*F;
    Dold = mappedDissipation(Q,p,cfg);

    Qp = Q;
    Qp(2:end-1,2:end-1,:) = Q(2:end-1,2:end-1,:) ...
        -dt/dxi*(Fhat(2:end-1,3:end,:)-Fhat(2:end-1,2:end-1,:)) ...
        -dt/deta*(Ghat(3:end,2:end-1,:)-Ghat(2:end-1,2:end-1,:)) ...
        +Dold(2:end-1,2:end-1,:);
    Up = applyTimeBoundaries(Qp./J3,UInf,wallSlope,gam);
    Qp = Up.*J3;

    [~,~,~,pp,~,Fp,Gp,isPhysicalPredictor] = primitiveAndFlux(Up,gam);
    if ~isPhysicalPredictor
        stable = false;
        failureMessage = 'The predictor step produced a non-physical state.';
        break
    end
    FhatP = J3.*Fp;
    GhatP = Gp-yXi3.*Fp;
    Dpred = mappedDissipation(Qp,pp,cfg);

    Qnew = Q;
    Qnew(2:end-1,2:end-1,:) = 0.5*( ...
        Q(2:end-1,2:end-1,:)+Qp(2:end-1,2:end-1,:) ...
        -dt/dxi*(FhatP(2:end-1,2:end-1,:)-FhatP(2:end-1,1:end-2,:)) ...
        -dt/deta*(GhatP(2:end-1,2:end-1,:)-GhatP(1:end-2,2:end-1,:)) ...
        +Dpred(2:end-1,2:end-1,:));
    Unew = applyTimeBoundaries(Qnew./J3,UInf,wallSlope,gam);
    Qnew = Unew.*J3;

    [~,~,~,~,~,~,~,isPhysicalNew] = primitiveAndFlux(Unew,gam);
    if ~isPhysicalNew
        stable = false;
        failureMessage = 'The corrector step produced a non-physical state.';
        break
    end

    dQ = Qnew(2:end-1,2:end-1,:)-Q(2:end-1,2:end-1,:);
    meanJ = mean(J(2:end-1,2:end-1),'all');
    reference = meanJ*[rhoInf,rhoInf*max(abs(uInf),1), ...
        rhoInf*max(abs(uInf),1),max(EInf,1)];
    for equation = 1:4
        Rall(equation,iteration) = ...
            sqrt(mean(dQ(:,:,equation).^2,'all'))/reference(equation);
    end

    Q = Qnew;
    dtHistory(iteration) = dt;
    pseudoTime = pseudoTime+dt;

    if cfg.output.verbose && mod(iteration,cfg.output.printEvery)==0
        residual = Rall(:,iteration);
        fprintf(['  [TIME ] iter %5d | Cont = %.3e | X-Mom = %.3e | ', ...
                 'Y-Mom = %.3e | Energy = %.3e | Rmax = %.3e | ', ...
                 'dt = %.3e\n'],iteration,residual(1),residual(2), ...
            residual(3),residual(4),max(residual),dt)
    end

    if iteration >= cfg.numerics.timeMinimumIterations
        i0 = max(1,iteration-cfg.numerics.timeResidualWindow+1);
        if max(Rall(:,i0:iteration),[],'all') < ...
                cfg.numerics.timeConvergenceTolerance
            converged = true;
            break
        end
    end
end

historyLength = max(1,min(iteration,nMax));
Rall = Rall(:,1:historyLength);
dtHistory = dtHistory(1:historyLength);
U = Q./J3;
[rho,u,v,p,a,~,~,~] = primitiveAndFlux(U,gam);

sol.method = 'Pseudo-time marching';
sol.Minf = inlet.Mach;
sol.thetaDeg = cfg.geometry.turnAngleDeg;
sol.gamma = gam;
sol.xi = xi;
sol.eta = eta;
sol.X = X;
sol.Y = Y;
sol.J = J;
sol.wallY = wallY;
sol.wallSlope = wallSlope;
sol.rho = rho;
sol.u = u;
sol.v = v;
sol.p = p;
sol.T = p./(rho*R);
sol.Mach = hypot(u,v)./a;
sol.freestream = inlet;
sol.diagnostics.coordinate = (1:historyLength).';
sol.diagnostics.coordinateName = 'Pseudo-time iteration';
sol.diagnostics.normalizedChange = Rall;
sol.residualHistory = max(Rall,[],1).';
sol.continuityResidualHistory = Rall(1,:).';
sol.xMomentumResidualHistory = Rall(2,:).';
sol.yMomentumResidualHistory = Rall(3,:).';
sol.energyResidualHistory = Rall(4,:).';
sol.dtHistory = dtHistory;
sol.iterations = historyLength;
lastFinite = find(isfinite(sol.residualHistory),1,'last');
if isempty(lastFinite)
    sol.finalResidual = NaN;
else
    sol.finalResidual = sol.residualHistory(lastFinite);
end
sol.pseudoTime = pseudoTime;
sol.converged = converged;
sol.stable = stable;
sol.failureMessage = failureMessage;
end

function [xi,eta,X,Y,J,yXi,wallY,wallSlope,dxi,deta] = mappedGrid(cfg,nx,ny)
xi = linspace(0,cfg.geometry.length,nx);
eta = linspace(0,1,ny).';
dxi = xi(2)-xi(1);
deta = eta(2)-eta(1);
slope = -tan(deg2rad(cfg.geometry.turnAngleDeg));
wall = zeros(1,nx);
wallSlope1D = zeros(1,nx);
mask = xi > cfg.geometry.cornerX;
wall(mask) = slope*(xi(mask)-cfg.geometry.cornerX);
wallSlope1D(mask) = slope;
[X,ETA] = meshgrid(xi,eta);
wallY = repmat(wall,ny,1);
wallSlope = repmat(wallSlope1D,ny,1);
J = repmat(cfg.geometry.inletHeight-wall,ny,1);
Y = wallY+ETA.*J;
yXi = (1-ETA).*wallSlope;
end

function U = applyTimeBoundaries(U,UInf,wallSlope,gam)
[ny,nx,~] = size(U);
U(:,1,:) = repmat(UInf,ny,1,1);
U(end,:,:) = repmat(UInf,1,nx,1);
U(2:end-1,end,:) = 2*U(2:end-1,end-1,:)-U(2:end-1,end-2,:);

% Replace a non-physical second-order outlet locally by first-order data.
rho = U(:,:,1);
rhou = U(:,:,2);
rhov = U(:,:,3);
Et = U(:,:,4);
p = (gam-1)*(Et-0.5*(rhou.^2+rhov.^2)./max(rho,eps));
bad = ~isfinite(rho(:,end)) | ~isfinite(p(:,end)) | ...
    rho(:,end)<=0 | p(:,end)<=0;
if any(bad)
    for k = 1:4
        field = U(:,:,k);
        field(bad,end) = field(bad,end-1);
        U(:,:,k) = field;
    end
end

rhoI = U(2,:,1);
uI = U(2,:,2)./rhoI;
vI = U(2,:,3)./rhoI;
EI = U(2,:,4);
pI = (gam-1)*(EI-0.5*rhoI.*(uI.^2+vI.^2));
speed = hypot(uI,vI);
m = wallSlope(1,:);
uW = speed./sqrt(1+m.^2);
vW = m.*uW;
U(1,:,1) = rhoI;
U(1,:,2) = rhoI.*uW;
U(1,:,3) = rhoI.*vW;
U(1,:,4) = pI/(gam-1)+0.5*rhoI.*speed.^2;
U(end,1,:) = UInf;
U(end,end,:) = UInf;
end

function D = mappedDissipation(Q,p,cfg)
D = zeros(size(Q));
cx = cfg.numerics.timeArtificialViscosityXi;
cy = cfg.numerics.timeArtificialViscosityEta;
sx = zeros(size(p));
sy = zeros(size(p));
sx(:,2:end-1) = abs(p(:,3:end)-2*p(:,2:end-1)+p(:,1:end-2))./ ...
    (abs(p(:,3:end))+2*abs(p(:,2:end-1))+abs(p(:,1:end-2))+eps);
sy(2:end-1,:) = abs(p(3:end,:)-2*p(2:end-1,:)+p(1:end-2,:))./ ...
    (abs(p(3:end,:))+2*abs(p(2:end-1,:))+abs(p(1:end-2,:))+eps);
for k = 1:4
    D(:,2:end-1,k) = D(:,2:end-1,k)+cx*sx(:,2:end-1).* ...
        (Q(:,3:end,k)-2*Q(:,2:end-1,k)+Q(:,1:end-2,k));
    D(2:end-1,:,k) = D(2:end-1,:,k)+cy*sy(2:end-1,:).* ...
        (Q(3:end,:,k)-2*Q(2:end-1,:,k)+Q(1:end-2,:,k));
end
end
