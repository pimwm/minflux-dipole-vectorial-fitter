function [outliers] = get_outliers(thetafinal,numiters,meritstore,parameters)
% This function filters outliers baed on found x/y position and on failed
% convergence within max. # iterations and on statistics of maximum 
% log-likelihood.
%
% copyright Sjoerd Stallinga, TU Delft, 2025

Lpar = parameters.Lpar;
outliers = (sqrt(thetafinal(1,:).^2+thetafinal(2,:).^2)>1.2*Lpar); 
outliers = outliers|(numiters==(parameters.Nitermax));
numoutliers = sum(outliers);

Nitermaxoutliers = 5;
oiter = 1;
while (oiter<Nitermaxoutliers)||(numoutliers>numoutliersprev)
  numoutliersprev = numoutliers;
  meritfinal = squeeze(meritstore(:,end))';
  meanmeritfinal = mean(meritfinal(~outliers));
  stdmeritfinal = std(meritfinal(~outliers));
  merit_threshold = meanmeritfinal-6*stdmeritfinal; % 4 sigma threshold too strict, but what is reasonable?
  outliers = outliers|(meritfinal<merit_threshold);
  numoutliers = sum(outliers);
  oiter = oiter+1;
end
fprintf('%i outliers\n',sum(outliers))

end

