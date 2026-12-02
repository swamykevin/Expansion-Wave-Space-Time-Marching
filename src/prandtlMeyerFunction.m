function nu = prandtlMeyerFunction(Mach, gamma)
%PRANDTLMEYERFUNCTION Return the Prandtl-Meyer angle in radians.
%
%   NU = PRANDTLMEYERFUNCTION(MACH, GAMMA) is defined for MACH >= 1.

if any(Mach(:) < 1)
    error('prandtlMeyerFunction:SubsonicInput', ...
        'The Prandtl-Meyer function is defined only for Mach >= 1.');
end

machTerm = sqrt(Mach.^2 - 1);
nu = sqrt((gamma+1)/(gamma-1)) .* ...
    atan(sqrt((gamma-1)/(gamma+1)) .* machTerm) - atan(machTerm);
end
