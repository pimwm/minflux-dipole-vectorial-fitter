function [Fisherstore,CRLBstore,chisquarestore] = get_fitmetrics(thetafinal,alldata,parameters)
% This function computes the Fisher matrix and CRLB, as well as the
% chi-square statistic for the final fit results.
%
% copyright Sjoerd Stallinga, TU Delft, 2017-2022
%

Xdoughnut = parameters.Xdoughnut; % x-positions doughnut
Ydoughnut = parameters.Ydoughnut; % y-positions doughnut
sigfac = parameters.sigfac; % width Gaussian PSF
amplitude = parameters.amplitude; % amplitude Gaussian PSF

Ncfg = parameters.Ncfg;
numparams = parameters.numparams;
Fisherstore = zeros(numparams,numparams,Ncfg);
CRLBstore = zeros(numparams,Ncfg);
chisquarestore = zeros(1,Ncfg);

for jcfg = 1:Ncfg
  theta = thetafinal(:,jcfg);
  x0 = theta(1);
  y0 = theta(2);
  pola = theta(3);
  azim = theta(4);
  Nph = theta(numparams-1);
  bg = theta(numparams);
  parameters.xemit = x0;
  parameters.yemit = y0;
  parameters.signalphotoncount = Nph;
  parameters.backgroundphotoncount = bg;
    
  X = x0-Xdoughnut;
  Y = y0-Ydoughnut;
  [PSF,PSFderivatives] = get_vecpsf_derivatives(X,Y,pola,azim,parameters);
  [Fisher,CRLB] = get_fisher_crlb(PSF,PSFderivatives,parameters);

  eta = sum(PSF(:));
  datacfg = squeeze(alldata(:,jcfg));
  mucfg = (Nph/eta)*PSF+bg;
  [chisquare,~,~] = get_chisquare(mucfg,datacfg,parameters);
  Fisherstore(:,:,jcfg) = Fisher;
  CRLBstore(:,jcfg) = CRLB;
  chisquarestore(jcfg) = chisquare;

end

end

