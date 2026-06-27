function [FisherMatrix,CRLB] = get_fisher_crlb(PSF,PSFderivatives,parameters)
% This function is for calculating the Fisher matrix and the CRLB given the
% PSF model.
%
% copyright Sjoerd Stallinga, TU Delft, 2025

numparams = parameters.numparams;
numders = numparams-2;
Nphindex = numparams-1;
bgindex = numparams;

keps = 1e3*eps;
Nph = parameters.signalphotoncount;
bg = parameters.backgroundphotoncount;
rnvar = (parameters.readnoisestd)^2;
M = length(PSF)-1;

% normalization factors
eta = sum(PSF(:));
detadr0 = sum(PSFderivatives,1);

% calculation of Poisson rates and derivatives
mu = (Nph/eta)*PSF+bg+rnvar;
mupos = double(mu>0).*mu + double(mu<0)*keps;
weight = 1./mupos;

dmudtheta = zeros(M+1,numparams);
for jp = 1:numders
  dmudtheta(:,jp) = (Nph/eta)*PSFderivatives(:,jp)-(Nph/eta^2)*PSF*detadr0(jp);
end
dmudtheta(:,Nphindex) = PSF/eta;
dmudtheta(:,bgindex) = ones(size(PSF));
  
% calculation Fisher matrix
FisherMatrix = zeros(numparams,numparams);
for ii = 1:numparams
  for jj = ii:numparams
    tempvec = weight.*dmudtheta(:,ii).*dmudtheta(:,jj);
    FisherMatrix(ii,jj) = sum(tempvec(:));
    FisherMatrix(jj,ii) = FisherMatrix(ii,jj);
  end
end

% regularization Fisher-matrix in order to circumvent possibility for
% inverting ill-conditioned matrix
if (rcond(FisherMatrix)>keps)
%   CRLB = sqrt(diag(inv(FisherMatrix+keps*eye(size(FisherMatrix)))));
  CRLB = sqrt(diag(pinv(FisherMatrix)));
else
  CRLB = zeros(numparams,1);
  % try scaling approach as probably photon count and/or background >>1
  % only works partially for axial dipole case where the problems are
  alphapar = 100/Nph;
  betapar = 100/max(abs(bg),keps);

  Amatinv = eye(numparams);

  % x0, y0
  Amatinv(1,1) = sqrt(alphapar)*sqrt(betapar);
  Amatinv(2,2) = sqrt(alphapar)*sqrt(betapar);

  % pola, azim, if fitted, SCALING IS NOT BASED ON ANYTHING
  if numparams >= 6
      Amatinv(3,3) = sqrt(alphapar)*sqrt(betapar);
      Amatinv(4,4) = sqrt(alphapar)*sqrt(betapar);
  end

  % Nph and bg
  Amatinv(Nphindex,Nphindex) = sqrt(alphapar)/sqrt(betapar);
  Amatinv(bgindex,bgindex) = sqrt(alphapar)/sqrt(betapar);

  FisherMatrix = Amatinv*FisherMatrix*transpose(Amatinv);
  FisherMatrixinv = pinv(FisherMatrix);
  FisherMatrixinv = transpose(Amatinv)*FisherMatrixinv*Amatinv;
  CRLB = sqrt(diag(FisherMatrixinv));
  CRLB = real(CRLB);
end

end

