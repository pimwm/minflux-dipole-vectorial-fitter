function [PSF,PSF_derivatives] = get_gausspsf_derivatives(X,Y,sigfac,amplitude)
% This function computes the Gaussian doughnut PSF and its derivatives 
% w.r.t. the relative position of the doughnut center compared to the 
% emitter position.
%
% copyright Sjoerd Stallinga, TU Delft, 2025

rrnorm = (X.^2+Y.^2)/2/sigfac^2;
PSF = amplitude*rrnorm.*exp(-rrnorm);
PSF_derivatives = zeros(length(X),2);
PSF_derivatives(:,1) = amplitude*(X/sigfac^2).*(1-rrnorm).*exp(-rrnorm);
PSF_derivatives(:,2) = amplitude*(Y/sigfac^2).*(1-rrnorm).*exp(-rrnorm);

end