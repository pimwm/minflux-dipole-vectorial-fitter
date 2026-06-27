function [eta,detadr0] = get_gaussefficiency(x0,y0,parameters)
% This function computes the efficiency factor for the Gaussian dougnut PSF
% i.e. the factor that takes into account that the total excitation 
% efficiency depends on the ground truth position of the emitter relative
% to the doughnut positions.
%
% copyright Sjoerd Stallinga, TU Delft, 2025

sigfac = parameters.sigfac;
amplitude = parameters.amplitude;
Xdoughnut = parameters.Xdoughnut;
Ydoughnut = parameters.Ydoughnut;
M = length(Xdoughnut)-1;

eta = 0;
detadr0 = zeros(2,1);
for jd = 1:M+1
  X = x0-Xdoughnut(jd);
  Y = y0-Ydoughnut(jd);
  rrnorm = (X.^2+Y.^2)/2/sigfac^2;
  PSF = amplitude*rrnorm.*exp(-rrnorm);
  eta = eta+PSF;
  dPSFdx0 = amplitude*(X/sigfac^2).*(1-rrnorm).*exp(-rrnorm);
  dPSFdy0 = amplitude*(Y/sigfac^2).*(1-rrnorm).*exp(-rrnorm);
  detadr0(1) = detadr0(1)+dPSFdx0;
  detadr0(2) = detadr0(2)+dPSFdy0;
end

end