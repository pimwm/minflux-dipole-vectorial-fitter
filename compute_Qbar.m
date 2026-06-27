% Compute Qbar0 and Qbar1 for given parameters

% Copyright Pim Meekel, TU Delft, 2026

function [Qbar0, Qbar1] = compute_Qbar(parameters)
    persistent cache
    if isempty(cache)
        cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
    end
    
    % Build a key from the parameters that affect Q (everything but L gives 
    % a different curve; L picks a point on that curve)
    key = sprintf('%.6f_%.6f_%.6f_%.6f', ...
                  parameters.NA, parameters.lambda, ...
                  parameters.refmed, parameters.Lpar);
    
    if isKey(cache, key)
        vals = cache(key);
        Qbar0 = vals(1);
        Qbar1 = vals(2);
        return
    end
    
    % --- compute as before ---
    NA = parameters.NA;
    lambda = parameters.lambda;
    refmed = parameters.refmed;
    L = parameters.Lpar;
    
    u = L * NA / (2 * lambda);
    Nv = 1000;
    v = linspace(1/Nv, 1, Nv);
    dv = 1/Nv;
    sintheta = v * NA / refmed;
    costheta = sqrt(1 - sintheta.^2);
    
    integrand0 = v .* (1 + costheta) ./ sqrt(costheta) .* besselj(1, 2*pi*u*v);
    Qbar0 = pi * sum(integrand0) * dv;
    
    integrand1 = v .* sintheta ./ sqrt(costheta) .* besselj(2, 2*pi*u*v);
    Qbar1 = sqrt(2) * pi * sum(integrand1) * dv;
    
    cache(key) = [Qbar0, Qbar1];
end