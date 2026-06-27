function [logL,gradlogL,HessianlogL] = likelihood(ndata,mu,dmudtheta,varfit)
% returns the log-likelihood, as well as first and second order
% derivatives w.r.t. the parameters for a noisy image M, measured in
% number of photons per pixel, and Poisson-rate mu with first order
% derivatives dmudtheta. The log-likelihood is Poisson+readout-noise based.
% The script can work for 1D ordered data/model: ndata and mu must be 
% vectors of the same length.
%
% copyright Sjoerd Stallinga, TU Delft, 2015-2025
%

arraysize_dmudtheta = size(dmudtheta);
numparams = arraysize_dmudtheta(end);

% calculation of weight factors
keps = 1e3*eps;
mupos = double(mu>0).*mu + double(mu<0)*keps;
weight = (ndata-mupos)./(mupos+varfit);
dweight = (ndata+varfit)./(mupos+varfit).^2;

% log-likelihood merit function
logLpixel = (ndata+varfit).*log(mupos+varfit)-(mupos+varfit);
logL = sum(logLpixel(:));

% gradient vector and Hessian matrix
gradlogL = zeros(1,numparams);
HessianlogL = zeros(numparams,numparams);
for ii = 1:numparams
  gradlogLpixel = weight.*dmudtheta(:,ii);
  gradlogL(ii) = sum(gradlogLpixel(:));
  for jj = 1:numparams
    HessianlogLpixel = -dweight.*dmudtheta(:,ii).*dmudtheta(:,jj);
    HessianlogL(ii,jj) = sum(HessianlogLpixel(:));
  end
end

% HessianlogL(1:2,3:4) = 0;
% HessianlogL(3:4,1:2) = 0;

end