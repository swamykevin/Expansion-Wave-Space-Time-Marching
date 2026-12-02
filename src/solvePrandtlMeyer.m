function results = solvePrandtlMeyer(configuration)
%SOLVEPRANDTLMEYER Solve a steady 2-D supersonic expansion-wave problem.
%
%   RESULTS = SOLVEPRANDTLMEYER(CONFIGURATION) marches the inviscid Euler
%   equations downstream using a body-fitted coordinate transformation and
%   the explicit MacCormack predictor-corrector method.
%
%   This is a space-marching method. It requires positive streamwise mass
%   flux and a supersonic solution throughout the computational domain.

validateConfiguration(configuration);

gamma = configuration.gas.gamma;
gasConstant = configuration.gas.R;
nEta = configuration.numerics.nEta;
CFL = configuration.numerics.CFL;
viscosityCoefficient = configuration.numerics.artificialViscosity;
maximumSteps = configuration.numerics.maxSteps;
minimumMach = configuration.numerics.minimumMach;
domainLength = configuration.geometry.length;
cornerX = configuration.geometry.cornerX;

eta = linspace(0,1,nEta).';
dEta = 1/(nEta-1);

inlet.Mach = configuration.inlet.Mach;
inlet.p = configuration.inlet.p;
inlet.rho = configuration.inlet.rho;
inlet.T = inlet.p/(inlet.rho*gasConstant);
inlet.a = sqrt(gamma*gasConstant*inlet.T);
inlet.V = inlet.Mach*inlet.a;
inlet.u = inlet.V;
inlet.v = 0;
inlet.flowAngle = 0;

theory = analyticalExpansionState(configuration,inlet);

initialState.rho = inlet.rho*ones(1,nEta);
initialState.u = inlet.u*ones(1,nEta);
initialState.v = inlet.v*ones(1,nEta);
initialState.p = inlet.p*ones(1,nEta);
[F,~] = primitiveToFlux(initialState,gamma);
[inletFlux,~] = primitiveToFlux(inlet,gamma);

storageBlock = 512;
storageCapacity = storageBlock;
xStore = zeros(1,storageCapacity);
hStore = zeros(1,storageCapacity);
machStore = zeros(nEta,storageCapacity);
pStore = zeros(nEta,storageCapacity);
rhoStore = zeros(nEta,storageCapacity);
temperatureStore = zeros(nEta,storageCapacity);
uStore = zeros(nEta,storageCapacity);
vStore = zeros(nEta,storageCapacity);

residualX = zeros(1,storageCapacity);
normalizedChange = zeros(4,storageCapacity);

xi = 0;
station = 0;
marchingStep = 0;
toleranceX = 100*eps(max(domainLength,1));

while true
    station = station + 1;
    if station > storageCapacity
        storageCapacity = storageCapacity + storageBlock;
        xStore(storageCapacity) = 0;
        hStore(storageCapacity) = 0;
        machStore(:,storageCapacity) = 0;
        pStore(:,storageCapacity) = 0;
        rhoStore(:,storageCapacity) = 0;
        temperatureStore(:,storageCapacity) = 0;
        uStore(:,storageCapacity) = 0;
        vStore(:,storageCapacity) = 0;
        residualX(storageCapacity) = 0;
        normalizedChange(:,storageCapacity) = 0;
    end

    state = fluxToPrimitive(F,gamma,gasConstant);
    [height,~,~] = geometryMetrics(xi,configuration);

    xStore(station) = xi;
    hStore(station) = height;
    machStore(:,station) = state.Mach.';
    pStore(:,station) = state.p.';
    rhoStore(:,station) = state.rho.';
    temperatureStore(:,station) = state.T.';
    uStore(:,station) = state.u.';
    vStore(:,station) = state.v.';

    if xi >= domainLength-toleranceX
        break
    end
    if marchingStep >= maximumSteps
        error('solvePrandtlMeyer:MaximumSteps', ...
            'The solver exceeded numerics.maxSteps before reaching the exit.');
    end
    if any(state.Mach <= minimumMach)
        error('solvePrandtlMeyer:NonSupersonicState', ...
            'Space marching failed because Mach <= %.6f at x = %.6g m.', ...
            minimumMach,xi);
    end

    marchingStep = marchingStep + 1;
    [height,wallSlope,heightSlope] = geometryMetrics(xi,configuration);
    etaX = (-wallSlope-eta*heightSlope)/height;

    physicalSpacing = height*dEta;
    machAngle = asin(1./state.Mach);
    characteristicSlope = max(abs(tan(state.flowAngle+machAngle)), ...
                              abs(tan(state.flowAngle-machAngle)));
    deltaXi = CFL*physicalSpacing/max(characteristicSlope);
    deltaXi = min(deltaXi,domainLength-xi);

    % Land exactly on the corner so a marching step never straddles the
    % geometry discontinuity.
    if xi < cornerX && xi+deltaXi > cornerX
        deltaXi = cornerX-xi;
    end
    if ~(isfinite(deltaXi) && deltaXi > 0)
        error('solvePrandtlMeyer:InvalidStep', ...
            'The CFL calculation produced an invalid step at x = %.6g m.',xi);
    end

    [~,G] = primitiveToFlux(state,gamma);

    predictorDerivative = zeros(4,nEta);
    for j = 1:nEta-1
        fluxEta = (F(:,j+1)-F(:,j))/dEta;
        transverseFluxEta = (G(:,j+1)-G(:,j))/dEta;
        predictorDerivative(:,j) = ...
            -(etaX(j)*fluxEta + transverseFluxEta/height);
    end
    predictorDerivative(:,nEta) = predictorDerivative(:,nEta-1);

    predictorDissipation = artificialViscosity(F,state.p,viscosityCoefficient);
    predictedF = F + deltaXi*predictorDerivative + predictorDissipation;

    xiNext = xi + deltaXi;
    predictedF = applyBoundaryConditions( ...
        predictedF,xiNext,configuration,inletFlux,theory,gamma);

    predictedState = fluxToPrimitive(predictedF,gamma,gasConstant);
    [~,predictedG] = primitiveToFlux(predictedState,gamma);

    [heightNext,wallSlopeNext,heightSlopeNext] = ...
        geometryMetrics(xiNext,configuration);
    etaXNext = (-wallSlopeNext-eta*heightSlopeNext)/heightNext;

    correctorDerivative = zeros(4,nEta);
    for j = 2:nEta
        fluxEta = (predictedF(:,j)-predictedF(:,j-1))/dEta;
        transverseFluxEta = (predictedG(:,j)-predictedG(:,j-1))/dEta;
        correctorDerivative(:,j) = ...
            -(etaXNext(j)*fluxEta + transverseFluxEta/heightNext);
    end
    correctorDerivative(:,1) = correctorDerivative(:,2);

    correctorDissipation = artificialViscosity( ...
        predictedF,predictedState.p,viscosityCoefficient);

    newF = 0.5*(F + predictedF + ...
        deltaXi*correctorDerivative + correctorDissipation);
    newF = applyBoundaryConditions( ...
        newF,xiNext,configuration,inletFlux,theory,gamma);

    referenceFlux = [abs(inletFlux(1)); ...
                     abs(inletFlux(2)); ...
                     inlet.rho*inlet.V^2; ...
                     abs(inletFlux(4))];
    normalizedChange(:,marchingStep) = ...
        max(abs(newF-F),[],2)./max(referenceFlux,eps);
    residualX(marchingStep) = xiNext;

    F = newF;
    xi = xiNext;

    if configuration.output.verbose && ...
            mod(marchingStep,configuration.output.printEvery) == 0
        residual = normalizedChange(:,marchingStep);
        fprintf(['  [SPACE] step %5d | x/L = %.4f | Cont = %.3e | ', ...
                 'X-Mom = %.3e | Y-Mom = %.3e | Energy = %.3e | ', ...
                 'Rmax = %.3e\n'],marchingStep,xi/domainLength, ...
            residual(1),residual(2),residual(3),residual(4),max(residual));
    end
end

xStore = xStore(1:station);
hStore = hStore(1:station);
machStore = machStore(:,1:station);
pStore = pStore(:,1:station);
rhoStore = rhoStore(:,1:station);
temperatureStore = temperatureStore(:,1:station);
uStore = uStore(:,1:station);
vStore = vStore(:,1:station);
residualX = residualX(1:marchingStep);
normalizedChange = normalizedChange(:,1:marchingStep);

yWall = zeros(size(xStore));
afterCorner = xStore > cornerX;
turnAngle = deg2rad(configuration.geometry.turnAngleDeg);
yWall(afterCorner) = -(xStore(afterCorner)-cornerX)*tan(turnAngle);

X = repmat(xStore,nEta,1);
Y = repmat(yWall,nEta,1) + eta*hStore;

finalWall.rho = rhoStore(1,end);
finalWall.u = uStore(1,end);
finalWall.v = vStore(1,end);
finalWall.p = pStore(1,end);
finalWall.T = temperatureStore(1,end);
finalWall.Mach = machStore(1,end);

results.config = configuration;
results.inlet = inlet;
results.theory = theory;
results.grid.x = xStore;
results.grid.eta = eta;
results.grid.X = X;
results.grid.Y = Y;
results.grid.wallY = yWall;
results.flow.Mach = machStore;
results.flow.p = pStore;
results.flow.rho = rhoStore;
results.flow.T = temperatureStore;
results.flow.u = uStore;
results.flow.v = vStore;
results.diagnostics.x = residualX;
results.diagnostics.normalizedStationChange = normalizedChange;
results.summary.numberOfStations = station;
results.summary.numberOfMarchingSteps = marchingStep;
results.summary.finalWall = finalWall;
end

function dissipation = artificialViscosity(F,pressure,coefficient)
nEta = size(F,2);
dissipation = zeros(size(F));

for j = 2:nEta-1
    pressureSensor = coefficient*abs( ...
        pressure(j+1)-2*pressure(j)+pressure(j-1)) / ...
        (pressure(j+1)+2*pressure(j)+pressure(j-1)+eps);
    dissipation(:,j) = pressureSensor*( ...
        F(:,j+1)-2*F(:,j)+F(:,j-1));
end
end

function F = applyBoundaryConditions( ...
    F,x,configuration,inletFlux,theory,gamma)

% Far-field boundary: undisturbed upstream flow.
F(:,end) = inletFlux;

% Wall boundary: exact isentropic state aligned with the wall.
if x > configuration.geometry.cornerX
    wallState = theory.downstream;
    [wallFlux,~] = primitiveToFlux(wallState,gamma);
    F(:,1) = wallFlux;
else
    F(:,1) = inletFlux;
end
end

function [height,wallSlope,heightSlope] = geometryMetrics(x,configuration)
cornerX = configuration.geometry.cornerX;
initialHeight = configuration.geometry.inletHeight;
turnAngle = deg2rad(configuration.geometry.turnAngleDeg);

if x <= cornerX
    height = initialHeight;
    wallSlope = 0;
    heightSlope = 0;
else
    wallSlope = -tan(turnAngle);
    heightSlope = -wallSlope;
    height = initialHeight + (x-cornerX)*heightSlope;
end
end

function validateConfiguration(configuration)
requiredGroups = {'gas','inlet','geometry','numerics','output'};
for group = requiredGroups
    if ~isfield(configuration,group{1})
        error('solvePrandtlMeyer:MissingConfiguration', ...
            'Missing configuration group: %s.',group{1});
    end
end

validateattributes(configuration.gas.gamma,{'numeric'}, ...
    {'scalar','real','finite','>',1});
validateattributes(configuration.gas.R,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(configuration.inlet.Mach,{'numeric'}, ...
    {'scalar','real','finite','>',1});
validateattributes(configuration.inlet.p,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(configuration.inlet.rho,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(configuration.geometry.turnAngleDeg,{'numeric'}, ...
    {'scalar','real','finite','nonnegative','<',90});
validateattributes(configuration.geometry.cornerX,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(configuration.geometry.inletHeight,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(configuration.geometry.length,{'numeric'}, ...
    {'scalar','real','finite','positive'});
validateattributes(configuration.numerics.nEta,{'numeric'}, ...
    {'scalar','integer','>=',3});
validateattributes(configuration.numerics.CFL,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<=',1});
validateattributes(configuration.numerics.artificialViscosity,{'numeric'}, ...
    {'scalar','real','finite','nonnegative'});
validateattributes(configuration.numerics.maxSteps,{'numeric'}, ...
    {'scalar','integer','positive'});
validateattributes(configuration.numerics.minimumMach,{'numeric'}, ...
    {'scalar','real','finite','>=',1});
validateattributes(configuration.output.printEvery,{'numeric'}, ...
    {'scalar','integer','positive'});

if configuration.geometry.cornerX >= configuration.geometry.length
    error('solvePrandtlMeyer:InvalidGeometry', ...
        'geometry.cornerX must be smaller than geometry.length.');
end
end
