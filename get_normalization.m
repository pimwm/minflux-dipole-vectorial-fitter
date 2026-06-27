function normint = get_normalization(PupilMatrix,parameters)
% This function computes the PSF normalization by evaluating the energy
% flow through the lens aperture
% 
% copyright Sjoerd Stallinga, TU Delft, 2015

% parameters
Npupil = parameters.Npupil;
NA = parameters.NA;
lambda = parameters.lambda;
samplingdistance = parameters.samplingdistance;
alpha = parameters.alpha;
beta = parameters.beta;

% entrance polarization vector
polpupil(1) = cos(alpha)*exp(1i*beta);
polpupil(2) = sin(alpha)*exp(-1i*beta);

% intensity matrix
normint = 0;
for itel = 1:2
  for jtel = 1:3
    pupmat = PupilMatrix{itel,jtel};
    normint = normint+sum(abs(pupmat(:)).^2)*abs(polpupil(itel))^2;
  end
end

% normalization to take into account discretization correctly
DxyPupil = 2*NA/lambda/Npupil;
normfac = DxyPupil^2/(samplingdistance)^2;
normint = normfac*normint;

% extra factor for absorption dipole averaging
normint = normint/3;

end

