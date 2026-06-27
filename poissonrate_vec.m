function [mu,dmudtheta] = poissonrate_vec(theta,parameters)
% Returns the Poisson-rates for all doughnut positions and all first order
% derivatives w.r.t. the parameters theta.
% 
% Uses the vectorial PSF instead of the Gaussian
%

numparams = length(theta); % # fit parameters = 6 for Vectorial PSF case
Xdoughnut = parameters.Xdoughnut; % x-positions doughnut
Ydoughnut = parameters.Ydoughnut; % y-positions doughnut
M = length(Xdoughnut)-1; % M+1 doughnut positions
% sigfac = parameters.sigfac; % width Gaussian PSF <---
% amplitude = parameters.amplitude; % amplitude Gaussian PSF <---

% set of fit parameters
x0 = theta(1);
y0 = theta(2);
pola = theta(3);
azim = theta(4);
Nph = theta(numparams-1);
bg = theta(numparams);

% Evaluate PSF and PSF derivatives
X = x0-Xdoughnut;
Y = y0-Ydoughnut;
[PSF,PSFderivatives] = get_vecpsf_derivatives(X,Y,pola,azim,parameters); % <---

% normalization factors
eta = sum(PSF(:));
detadr0 = sum(PSFderivatives,1);

% get Poisson rate and derivatives
mu = (Nph/eta)*PSF+bg;

% get derivatives of Poisson rate w.r.t. fit parameters
dmudtheta = zeros(M+1,numparams);
for jp = 1:numparams-2
  dmudtheta(:,jp) = (Nph/eta)*PSFderivatives(:,jp)-(Nph/eta^2)*PSF*detadr0(jp);
end
dmudtheta(:,numparams-1) = PSF/eta;
dmudtheta(:,numparams) = ones(size(PSF));

end