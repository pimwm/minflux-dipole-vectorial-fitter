% Prints a summary of fit quality (bias, spread of bias, sigma, CRLB)
% for all parameters: x, y, pola, azim, Nph, bg.
% Averages over the circular ROI defined by Lpar.
% 
% copyright Pim Meekel, TU Delft, 2026

clear all

fprintf('\n=== Running %s ===\n\n', mfilename);

simulation_case = 'vectorial_fixed_tilted_azim60'; % 1/4 1/4
simulation_case = strcat(simulation_case,'_vec_doublecircle_Nxy11_initvalue_x0y0approx'); % 1/4 1/4
mydatadir = fullfile(pwd, '/');
casename = strcat('fitdata/',num2str(simulation_case));

Nxy = 11;

parameters = set_parameters_minfluxfitter;
Lpar = parameters.Lpar;
numparams = parameters.numparams; % should be 6: [x, y, pola, azim, Nph, bg]

allxy_groundtruth = linspace(-Lpar/2, Lpar/2, Nxy);
[XX,YY] = meshgrid(allxy_groundtruth, allxy_groundtruth);
Lparmask = double(sqrt(XX.^2+YY.^2) <= (1+1/Nxy)*Lpar/2);
Nmask = sum(Lparmask(:));

% collect per-grid-point stats: bias (mean), sigma (std), CRLB, outlier fraction
bias_map     = zeros(Nxy, Nxy, numparams); % fit - truth: GT-subtracted for all params
sigma_map    = zeros(Nxy, Nxy, numparams); % thetastdmeanall:  std over noise realizations
crlb_map     = zeros(Nxy, Nxy, numparams); % CRLBmedianall
outlier_map  = zeros(Nxy, Nxy);            % fraction of outliers removed
avnumiters_map = zeros(Nxy, Nxy);        % average number of iterations until convergence

for iix = 1:Nxy
  for iiy = 1:Nxy
    fname = fullfile(mydatadir, strcat(casename,'_iix',num2str(iix),'_iiy',num2str(iiy),'.mat'));
    load(fname, 'thetastoreall', 'CRLBmedianall', 'outliersall', 'avnumitersall', 'Nphotonsall', 'parameters');

    pola_gt    = parameters.pola;
    azim_gt    = parameters.azim;
    Ncfg_local = size(thetastoreall, 2);
    thetafinal_raw = squeeze(thetastoreall(:, :, end, 1));  % numparams x Ncfg, raw fits

    % choose the d or -d representative closest to ground truth (PSF is invariant to d -> -d)
    for jcfg = 1:Ncfg_local
      pf = thetafinal_raw(3, jcfg); af = thetafinal_raw(4, jcfg);
      if sin(pf)*sin(pola_gt)*cos(af - azim_gt) + cos(pf)*cos(pola_gt) < 0
        thetafinal_raw(3, jcfg) = pi - pf;
        thetafinal_raw(4, jcfg) = mod(af + pi, 2*pi);
      end
    end

    % signed differences: angdiff (wraps to [-pi,pi]) for angles, raw for positions and photons
    thetadiff = zeros(numparams, Ncfg_local);
    thetadiff(1, :) = thetafinal_raw(1, :) - parameters.x0center;
    thetadiff(2, :) = thetafinal_raw(2, :) - parameters.y0center;
    thetadiff(3, :) = mod(thetafinal_raw(3, :) - pola_gt + pi, 2*pi) - pi;
    thetadiff(4, :) = mod(thetafinal_raw(4, :) - azim_gt + pi, 2*pi) - pi;
    thetadiff(numparams-1, :) = thetafinal_raw(numparams-1, :) - Nphotonsall(1);
    thetadiff(numparams,   :) = thetafinal_raw(numparams,   :) - parameters.backgroundphotoncount;

    good = ~logical(outliersall(:, 1));
    bias_map(iix, iiy, :)    = mean(thetadiff(:, good), 2);
    sigma_map(iix, iiy, :)   = std(thetadiff(:, good), [], 2);
    crlb_map(iix, iiy, :)    = CRLBmedianall(:, 1);
    outlier_map(iix, iiy)    = mean(outliersall(:, 1));
    avnumiters_map(iix, iiy) = mean(avnumitersall(:, 1));
  end
end

% mask and average over ROI
avg_bias  = zeros(numparams,1);
std_bias  = zeros(numparams,1); % spread of bias across the field
avg_sigma = zeros(numparams,1);
avg_crlb  = zeros(numparams,1);
for jp = 1:numparams
  b  = bias_map(:,:,jp);
  s  = sigma_map(:,:,jp);
  c  = crlb_map(:,:,jp);
  avg_bias(jp)  = sum(b(Lparmask==1)) / Nmask;
  std_bias(jp)  = std(b(Lparmask==1));
  avg_sigma(jp) = sum(s(Lparmask==1)) / Nmask;
  avg_crlb(jp)  = sum(c(Lparmask==1)) / Nmask;
end

% unit conversion: angles rad -> deg
rad2deg = 180/pi;

fprintf('\n=== Fit quality summary: %s ===\n\n', simulation_case);
fprintf('%-10s  %12s  %12s  %12s  %12s\n', ...
  'param', 'avg bias', 'delta bias', 'avg sigma', 'avg CRLB');
fprintf('%-10s  %12s  %12s  %12s  %12s\n', ...
  '', '(mean)', '(field std)', '(precision)', '(theory)');
fprintf('%s\n', repmat('-',1,66));

labels = {'x [nm]','y [nm]','pola [deg]','azim [deg]','Nph [phot]','bg [phot]'};
scale  = [1, 1, rad2deg, rad2deg, 1, 1];

for jp = 1:numparams
  sc = scale(jp);
  fprintf('%-12s  %10.4f  %10.4f  %10.4f  %10.4f\n', ...
    labels{jp}, sc*avg_bias(jp), sc*std_bias(jp), sc*avg_sigma(jp), sc*avg_crlb(jp));
end

avg_outlier_frac = sum(outlier_map(Lparmask==1)) / Nmask;
avg_numiters     = sum(avnumiters_map(Lparmask==1)) / Nmask;
fprintf('\nOutlier fraction: %.1f%% of fits removed before computing sigma\n', 100*avg_outlier_frac);
fprintf('Avg iterations:   %.2f iterations per fit (mean over ROI)\n', avg_numiters);
fprintf('(sigma < CRLB is expected for biased estimators: CRLB only lower-bounds variance of unbiased estimators;\n');
fprintf(' boundary clipping and poor Hessian conditioning act as shrinkage, reducing variance at the cost of bias)\n');
fprintf('\n');
fprintf('avg bias:   mean of (fit - truth) across the ROI\n');
fprintf('delta bias: std of the bias across grid points (field uniformity)\n');
fprintf('avg sigma:  mean fit precision (std over noise realizations, outliers excluded)\n');
fprintf('avg CRLB:   mean Cramer-Rao lower bound\n');
