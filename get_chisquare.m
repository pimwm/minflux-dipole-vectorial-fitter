function [chisquare,chisquaremean,chisquarestd] = get_chisquare(mucfg,ndata,parameters)
% This function evaluates the chi-square statistic and the expected mean
% and std for a sum of Poisson-distributed variables.
%
% copyright Sjoerd Stallinga, TU Delft, 2017

rnvar = (parameters.readnoisestd)^2;

normdiff = (mucfg-ndata).^2./(mucfg+rnvar);
chisquare = sum(normdiff(:));

% offset between log(likelihood) and chisquare:
% log(likelihood) \approx -( chisquare + sum(sum(log(2*pi*mu))) )/2
% chisquare = chisquare+sum(sum(sum(log(2*pi*mu))));

% theoretical mean and std
numpixels = numel(mucfg);
chisquaremean = numpixels;
chisquarestd = 2*numpixels+sum(1./(mucfg(:)+rnvar));
% [Mx,My,Mz] = size(PSF);
% chisquaremean = Mx*My*Mz;
% chisquarestd = 2*Mx*My*Mz+sum(sum(sum(1./(mu+rnvar))));
chisquarestd = sqrt(chisquarestd);

end

