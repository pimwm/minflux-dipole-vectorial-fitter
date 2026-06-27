function thetainit = initialvalues(datacfg,parameters)
% This function provides initial values for the fit parameters by means of
% a phasor estimate for (x0,y0), orientation estimates (pola0,azim0) from
% the L-dependence of per-ring phasor estimates (equations 38-39), and
% linear regression for (N0,b0) using the vectorial PSF at the estimated
% position and orientation.
% 
% Using the vectorial PSF for the N/b regression (instead of the Gaussian)
% ensures the PSF shape matches the actual asymmetric dipole photon
% distribution, so b0 stays near the true background without needing to
% clamp b >= 0 (which would introduce bias).
%
% copyright Sjoerd Stallinga / Pim Meekel, TU Delft, 2025-2026
%

Xdoughnut = parameters.Xdoughnut;
Ydoughnut = parameters.Ydoughnut;
Lpar      = parameters.Lpar;

M = length(Xdoughnut)-1;

%% ======================================================================
%  Step 1: Phasor position estimate (geometry-independent)
%  ======================================================================

Npar = sum(datacfg(2:end)) - M*datacfg(1);
Npar = max(Npar, 1);

x0 = -sum(Xdoughnut(2:end) .* datacfg(2:end)) / Npar;
y0 = -sum(Ydoughnut(2:end) .* datacfg(2:end)) / Npar;


% clip to bring outliers back to reasonable range
r0 = sqrt(x0^2 + y0^2);
ringfac = 0.8;
if r0 > ringfac*Lpar/2
  x0 = (x0/r0) * ringfac*Lpar/2;
  y0 = (y0/r0) * ringfac*Lpar/2;
end

%% ======================================================================
%  Step 2: Dipole orientation from L-dependence of phasor bias
%  ======================================================================
% Must come before the N/b regression because the vectorial PSF needs
% (pola0, azim0).

radii        = sqrt(Xdoughnut(2:end).^2 + Ydoughnut(2:end).^2);
unique_radii = uniquetol(radii, 1e-6);

% Default fallback orientation
pola = pi/2;
azim = 0;

if numel(unique_radii) == 2   % proper double-circle TCP

    r_inner = unique_radii(1);
    r_outer = unique_radii(2);

    inner_idx = find(abs(radii - r_inner) < 1e-6) + 1;
    outer_idx = find(abs(radii - r_outer) < 1e-6) + 1;

    Xdoughnut1 = Xdoughnut([1; inner_idx(:)]);
    Ydoughnut1 = Ydoughnut([1; inner_idx(:)]);
    datacfg1   = datacfg(  [1; inner_idx(:)]);

    Xdoughnut2 = Xdoughnut([1; outer_idx(:)]);
    Ydoughnut2 = Ydoughnut([1; outer_idx(:)]);
    datacfg2   = datacfg(  [1; outer_idx(:)]);

    L1 = 2 * r_inner;
    L2 = 2 * r_outer;

    parameters1          = parameters;
    parameters1.Xdoughnut = Xdoughnut1;
    parameters1.Ydoughnut = Ydoughnut1;
    parameters1.Lpar      = L1;

    parameters2          = parameters;
    parameters2.Xdoughnut = Xdoughnut2;
    parameters2.Ydoughnut = Ydoughnut2;
    parameters2.Lpar      = L2;

    [x1, y1, ~, ~] = phasor_and_photon_estimate(datacfg1, parameters1);
    [x2, y2, ~, ~] = phasor_and_photon_estimate(datacfg2, parameters2);

    % [Qbar0_L1, Qbar1_L1] = compute_Qbar(parameters1);
    % [Qbar0_L2, Qbar1_L2] = compute_Qbar(parameters2);

    Dx   = x1 - x2;
    Dy   = y1 - y2;
    Dmag = sqrt(Dx^2 + Dy^2);

    if Dmag > 1e-6
        azim = atan2(-Dx, Dy);
        if azim < 0
            azim = azim + 2*pi;
        end

        C1 = (L1/2) * sqrt(2) * Qbar1_L1 * Qbar0_L1;
        A1 = Qbar0_L1^2;
        B1 = 2 * Qbar1_L1^2;

        C2 = (L2/2) * sqrt(2) * Qbar1_L2 * Qbar0_L2;
        A2 = Qbar0_L2^2;
        B2 = 2 * Qbar1_L2^2;

        pola     = pi/4;   % fallback if no real root found
        best_err = Inf;

        for sgn = [1]
            D = sgn * Dmag;
            p = [ D*A1*A2, ...
                 -(C1*A2 - C2*A1), ...
                  D*(A1*B2 + A2*B1), ...
                 -(C1*B2 - C2*B1), ...
                  D*B1*B2 ];
            r = roots(p);
            for jr = 1:length(r)
                if abs(imag(r(jr))) < 1e-10 && real(r(jr)) > 0
                    t_cand = real(r(jr));
                    a_cand = atan(t_cand);
                    f1  = C1 * t_cand / (A1*t_cand^2 + B1);
                    f2  = C2 * t_cand / (A2*t_cand^2 + B2);
                    err = (abs(f1 - f2) - Dmag)^2;
                    if err < best_err && a_cand > 0.01 && a_cand < pi/2 - 0.01
                        best_err = err;
                        pola     = a_cand;
                    end
                end
            end
        end
    end
end

%% ======================================================================
%  Step 3: N0, b0 from linear regression using the vectorial PSF
%  ======================================================================
% Call poissonrate_vec with N=1, b=0 to get the normalized PSF shape H at
% each doughnut spot.  With N_ph=1 and bg=0 the model gives mu_k = H_k,
% where sum(H_k)=1, so the regression directly estimates N0 and b0 in
% photon units.

theta_shape = [x0; y0; pola; azim; 1; 0];
[PSF_vec, ~] = poissonrate_vec(theta_shape, parameters);

% Safety: re-normalise in case of any numerical drift
eta_vec = sum(PSF_vec);
if eta_vec > 0
    PSF_vec = PSF_vec / eta_vec;
else
    % Degenerate: fall back to uniform shape
    PSF_vec = ones(size(PSF_vec)) / numel(PSF_vec);
end

% Unweighted linear regression: datacfg ≈ N0*PSF_vec + b0
Amat = [mean(PSF_vec.^2), mean(PSF_vec); ...
        mean(PSF_vec),    1             ];
bvec = [mean(PSF_vec .* datacfg); ...
        mean(datacfg)            ];
avec = Amat \ bvec;
N0   = avec(1);
b0   = avec(2);

% Clip to physically reasonable range (wide bounds, no sign constraint on b)
Nsum = sum(datacfg);
N0   = min(N0,  10*Nsum);
N0   = max(N0, 0.1*Nsum);
b0   = min(b0,  0.5*Nsum);
b0   = max(b0, -0.5*Nsum);

%% ======================================================================
%  Assemble
%  ======================================================================

thetainit = [x0, y0, pola, azim, N0, b0];

end


%% ========================================================================
%  Helper: phasor position estimate for one ring (used in Step 2)
%  N/b estimation here still uses Gaussian PSF because it only provides
%  x1,y1,x2,y2 needed for the orientation estimate — N/b are discarded.
%  ========================================================================
function [x0, y0, N0, b0] = phasor_and_photon_estimate(datacfg, parameters)

    sigfac    = parameters.sigfac;
    amplitude = parameters.amplitude;
    Xdoughnut = parameters.Xdoughnut;
    Ydoughnut = parameters.Ydoughnut;
    Lpar      = parameters.Lpar;
    M         = length(Xdoughnut) - 1;

    Npar = sum(datacfg(2:end)) - M * datacfg(1);
    Npar = max(Npar, 1);
    x0 = -sum(Xdoughnut(2:end) .* datacfg(2:end)) / Npar;
    y0 = -sum(Ydoughnut(2:end) .* datacfg(2:end)) / Npar;

    r0 = sqrt(x0^2 + y0^2);
    ringfac = 0.8;
    if r0 > ringfac * Lpar / 2
        x0 = (x0/r0) * ringfac * Lpar/2;
        y0 = (y0/r0) * ringfac * Lpar/2;
    end

    X = x0 - Xdoughnut;
    Y = y0 - Ydoughnut;
    [PSF, ~] = get_gausspsf_derivatives(X, Y, sigfac, amplitude);
    eta = sum(PSF(:));
    PSF = PSF / eta;

    Amat = [mean(PSF.^2), mean(PSF); mean(PSF), 1];
    bvec = [mean(PSF .* datacfg); mean(datacfg)];
    avec = Amat \ bvec;
    N0   = avec(1);
    b0   = avec(2);

    Nsum = sum(datacfg);
    N0   = min(N0,  10*Nsum);
    N0   = max(N0, 0.1*Nsum);
    b0   = min(b0,  0.5*Nsum);
    b0   = max(b0, -0.5*Nsum);
end