function Mach = inversePrandtlMeyer(nuTarget, gamma)
%INVERSEPRANDTLMEYER Invert the Prandtl-Meyer function by bisection.
%
%   MACH = INVERSEPRANDTLMEYER(NUTARGET, GAMMA) accepts NUTARGET in
%   radians and returns the corresponding supersonic Mach number.

if ~isscalar(nuTarget) || ~isfinite(nuTarget) || nuTarget < 0
    error('inversePrandtlMeyer:InvalidAngle', ...
        'The target angle must be a finite, nonnegative scalar.');
end

lowerMach = 1.0;
upperMach = 50.0;
maximumAngle = prandtlMeyerFunction(upperMach, gamma);

if nuTarget > maximumAngle
    error('inversePrandtlMeyer:AngleOutOfRange', ...
        'The requested angle exceeds the supported Mach-number range.');
end

for iteration = 1:200
    middleMach = 0.5*(lowerMach + upperMach);
    middleAngle = prandtlMeyerFunction(middleMach, gamma);

    if middleAngle < nuTarget
        lowerMach = middleMach;
    else
        upperMach = middleMach;
    end

    if upperMach-lowerMach < 1.0e-12
        break
    end
end

Mach = 0.5*(lowerMach + upperMach);
end
