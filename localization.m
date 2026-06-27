function [thetastore,meritstore,Hessianstore,numiters] = localization(alldata,parameters)
% This function finds the fit parameters for fitting a single 2D-image
% with a fully vectorial PSF model. 
%
% copyright Sjoerd Stallinga, TU Delft, 2017-2021
%

% parameter settings
dims = size(alldata);
M = dims(1)-1;
Ncfg = parameters.Ncfg;
numparams = parameters.numparams;
Nitermax = parameters.Nitermax;
varfit = parameters.varfit;
optmethod = parameters.optmethod;
tollim = parameters.tollim;
runinserial = parameters.runinserial;

plotrange = [];

roisizex = 1.2*parameters.Lpar;
roisizey = 1.2*parameters.Lpar;

% pre-allocation
thetastore = zeros(numparams,Ncfg,Nitermax+1);
meritstore = zeros(Ncfg,Nitermax+1);
Hessianstore = zeros(numparams,Ncfg);
numiters = zeros(1,Ncfg);

if runinserial
  numworkersarg = Inf;
  p = gcp('nocreate');
  if isempty(p)
    myparpool = parpool;
  end
else
  numworkersarg = 0;
end

parfor (jcfg = 1:Ncfg,numworkersarg)

% for jcfg = 1:Ncfg
  
%   if Ncfg>1
%     fprintf('fitting random instance # %i...\n',jcfg)
%   else
%     fprintf('fitting ...\n')
%   end
  
  % parameters iteration loop
  monitor = 2*tollim;
  hescoef = 1;
  alamda = 1;
  alamdafac = 5;

  % rename the spot
  datacfg = squeeze(alldata(:,jcfg));
  
  % initial value estimation for the different fit parameters
  theta0 = initialvalues(datacfg,parameters);

  % % ground truth values as initial parameter estimate
  % theta0(1) = parameters.x0center;
  % theta0(2) = parameters.y0center;
  % theta0(3) = parameters.signalphotoncount;
  % theta0(4) = parameters.backgroundphotoncount;

  % initial values and max/min values
  x0 = theta0(1);
  y0 = theta0(2);
  pola = theta0(3);
  azim = theta0(4);
  Nph = theta0(numparams-1);
  bg = theta0(numparams);
  thetainit = [x0,y0,pola,azim,Nph,bg];
  thetamax = [roisizex/2,roisizey/2, pi, 2*pi, 10*Nph,max(Nph/(M+1),10*bg)];
  % thetamin = [-roisizex/2,-roisizey/2,Nph/10,1e-3];
  thetamin = [-roisizex/2,-roisizey/2, -pi, 0,  Nph/10,-max(Nph/(M+1),10*bg)]; % !! unphysical negative lower limit bg for avoiding bias !!
  
  % enforce physical boundaries in parameter space by "trust region reflective operation"
  for jj=1:length(thetainit)-2
    if thetainit(jj)>thetamax(jj)
      thetainit(jj) = 2*thetamax(jj)-thetainit(jj);
    end
    if thetainit(jj)<thetamin(jj)
      thetainit(jj) = 2*thetamin(jj)-thetainit(jj);
    end
  end
  
  % double check to enforce physical boundaries in parameter space
  for jj=1:length(thetainit)-2
    if (thetainit(jj)>thetamax(jj))||(thetainit(jj)<thetamin(jj))
      thetainit(jj) = (thetamin(jj)+thetamax(jj))/2;
    end
  end
    
% enforce x and y position to be within the MINFLUX search circle
sqradiusmax = (((thetamax(1)-thetamin(1))/2)^2+((thetamax(2)-thetamin(2))/2)^2)/2;
sqradius = thetainit(1)^2+thetainit(2)^2;
if (sqradius>sqradiusmax)
  thetainit(1:2) = (thetamin(1:2)+thetamax(1:2))/2;
end

% start iteration loop
  
% implementation with fmincon
%   options = optimoptions('fmincon','Algorithm','trust-region-reflective',...
%     'GradObj','on','Hessian','user-supplied','Display','off','TolFun',1e-6,'MaxIter',Nitermax);
%   ObjectiveFunction = @(theta)meritfun(theta,spotscfg,parameters);
%   [theta,merit] = fmincon(ObjectiveFunction,thetainit,[],[],[],[],thetamin,thetamax,[],options);
%   merit = -merit;

  iiter = 1;
  theta = thetainit;
  [mu,dmudtheta] = poissonrate_vec(theta,parameters);
  [merit,grad,Hessian] = likelihood(datacfg,mu,dmudtheta,varfit);
  thetaretry = (thetamax+thetamin)/2;
  meritprev = merit;
  
  thetatemp = zeros(numparams,Nitermax+1);
  merittemp = zeros(1,Nitermax+1);
  thetatemp(:,1) = theta;
  merittemp(1) = merit;
  
  while ((iiter<=Nitermax) && (monitor>tollim))

    switch optmethod
      case 'levenbergmarquardt'     
  % check for det(H)=0 in order to avoid inversion of H
        matty = hescoef*Hessian+alamda*diag(diag(Hessian));
        if (abs(det(matty))>2*eps) 
          thetatry = thetaupdate(theta,thetamax,thetamin,thetaretry,grad,Hessian,hescoef,alamda);
          [mu,dmudtheta] = poissonrate_vec(thetatry,parameters);
          [merittry,gradtry,Hessiantry] = likelihood(datacfg,mu,dmudtheta,varfit);
          dmerit = merittry-merit;
          if (dmerit<0)
            alamda = alamdafac*alamda;
          else
            alamda = alamda/alamdafac;
            theta = thetatry;
            merit = merittry;
            grad = gradtry;
            Hessian = Hessiantry;
            dmerit = merit-meritprev;
            monitor = abs(dmerit/merit);
            meritprev = merit;
            thetaretry = theta;
            % thetaretry = thetainit;
          end
        else
          alamda = alamdafac*alamda;
        end  
      case 'newtonraphson'
        hescoef = 0;
        alamda = 1;
        theta = thetaupdate(theta,thetamax,thetamin,thetaretry,grad,Hessian,hescoef,alamda);
        [mu,dmudtheta] = poissonrate_vec(theta,parameters);
        [merit,grad,Hessian] = likelihood(datacfg,mu,dmudtheta,varfit);
        dmerit = merit-meritprev;
        monitor = abs(dmerit/merit);
        meritprev = merit;
        thetaretry = theta;
    end

    % store values and update counter
    thetatemp(:,iiter+1) = theta;
    merittemp(iiter+1) = merit;
    iiter = iiter+1;
  end
 
% store values
  numiters(jcfg) = iiter-1;
  for jiter = iiter+1:Nitermax+1
    thetatemp(:,jiter) = theta;
    merittemp(jiter) = merit;
  end
  thetastore(:,jcfg,:) = thetatemp;
  meritstore(jcfg,:) = merittemp;
  Hessianstore(:,jcfg) = sqrt(-diag(inv(Hessian)));
  
% plot fit instance
  if ismember(jcfg,plotrange)
    plot_fitinstance(datacfg,mu,theta,Hessian,parameters)
  end
  
end

% add offset to merit function
% meritoffset = meritoffsetcalc(alldata,varfit);
% for jiter = 1:Nitermax+1
%   meritstore(:,jiter) = meritstore(:,jiter)+meritoffset;
% end

% delete(parpool)
