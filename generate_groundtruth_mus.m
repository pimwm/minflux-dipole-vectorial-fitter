function [groundtruth,allmus] = generate_groundtruth_mus(Ninst,Nreps,parameters)
% This function generates random ground truth values for x, y, depending on the fit mode.
%
% Ninst = # random instances
% Nreps = # repeats of each of these instances with a different noise realization
% parameters = various parameter settings
% 
% copyright Sjoerd Stallinga, TU Delft, 2025

% parameters
Xdoughnut = parameters.Xdoughnut;
Ydoughnut = parameters.Ydoughnut;
M = length(Xdoughnut)-1;

pola = parameters.pola;
azim = parameters.azim;
alpha = parameters.alpha;
beta = parameters.beta;

% dipole vector
dipor(1) = sin(pola)*cos(azim);
dipor(2) = sin(pola)*sin(azim);
dipor(3) = cos(pola);

% entrance polarization vector
polpupil(1) = cos(alpha)*exp(1i*beta);
polpupil(2) = sin(alpha)*exp(-1i*beta);

% total number of configurations
Ncfg = Nreps*Ninst;
parameters.Ncfg = Ncfg;

% uniform spread of ground truth xy-positions
temprsq = (parameters.xyspread)^2*rand(1,Ninst);
% % Gaussian spread of ground truth xy-positions
% temprsq = (parameters.xyspread)^2*randn(1,Ninst);
tempphi = 2*pi*rand(1,Ninst);
tempx = sqrt(temprsq).*cos(tempphi);
tempy = sqrt(temprsq).*sin(tempphi);
tempx = tempx+parameters.x0center;
tempy = tempy+parameters.y0center;

allmus = zeros(parameters.M+1,Ninst);

switch parameters.groundtruthmodel
  case 'Gaussian'

    % using Gaussian PSF model for ground truth PSF model
    sigfac = parameters.sigfac;
    amplitude = parameters.amplitude;
    for jinst = 1:Ninst
      X = tempx(jinst)-Xdoughnut;
      Y = tempy(jinst)-Ydoughnut;
      [PSF,~] = get_gausspsf_derivatives(X,Y,sigfac,amplitude);
      eta = sum(PSF(:));
      PSF = PSF/eta;
      allmus(:,jinst) = PSF;
    end

  case 'vectorial'
    
    % using vectorial PSF model for ground truth PSF model

    % parallel computing settings
    Ninstparmin = 12; % minimum size parfor loop
    if Ninst>Ninstparmin
      numworkersarg = Inf;
      p = gcp('nocreate');
      if isempty(p)
        myparpool = parpool;
      end
    else
      numworkersarg = 0;
    end
    
    % calculate pupil matrix once (does not depend on emitter position)
    if isfield(parameters, 'PupilMatrix')
      PupilMatrix_gt = parameters.PupilMatrix;
      wavevector_gt  = parameters.wavevector;
    else
      [~,~,wavevector_gt,~,~,PupilMatrix_gt] = get_pupil_matrix(parameters);
    end

    % for jinst = 1:Ninst
    parfor (jinst = 1:Ninst,numworkersarg)
      PupilMatrix = PupilMatrix_gt;
      wavevector  = wavevector_gt;
      PSFnorm = 0;
      PSFtemp = zeros(M+1,1);
      for jd = 1:M+1
        xemit = tempx(jinst)-Xdoughnut(jd);
        yemit = tempy(jinst)-Ydoughnut(jd);
        zemit = 0;

        % phase contribution due to position of the emitter
        Wpos = xemit*wavevector{1}+yemit*wavevector{2}+zemit*wavevector{3};
        PositionPhaseMask = exp(-1i*Wpos);
    
        % compute field matrix elements
        FieldMatrix0 = zeros(2,3);
        for itel = 1:2
          for jtel = 1:3
            pupmatpos = PositionPhaseMask.*PupilMatrix{itel,jtel};
            FieldMatrix0(itel,jtel) = sum(pupmatpos(:));
          end
        end
    
        % normalization field matrix elements
        Npupil = parameters.Npupil;
        Mimage = parameters.Mx;
        Lczt = Npupil+Mimage-1;
        FieldMatrix0 = 4*FieldMatrix0/Lczt^2/Npupil^2; % !! double check !!
    
        % calculation of electric field components
        Ex = polpupil(1)*FieldMatrix0(1,1)+polpupil(2)*FieldMatrix0(2,1);
        Ey = polpupil(1)*FieldMatrix0(1,2)+polpupil(2)*FieldMatrix0(2,2); 
        Ez = polpupil(1)*FieldMatrix0(1,3)+polpupil(2)*FieldMatrix0(2,3); 
    
        % calculation of expected photon count for free absorption dipole
        if strcmp(parameters.dipoletype,'free')
          PSF = (1/3)*(abs(Ex).^2+abs(Ey).^2+abs(Ez).^2);
        end
    
        % calculation of expected photon count for fixed absorption dipole 
        if strcmp(parameters.dipoletype,'fixed')
          Ec = dipor(1)*Ex+dipor(2)*Ey+dipor(3)*Ez;
          PSF = abs(Ec).^2;
        end
            
        PSFtemp(jd) = PSF;
        PSFnorm = PSFnorm+PSF;
      end
      allmus(:,jinst) = PSFtemp/PSFnorm;
    end
end

% make Nreps replica's
groundtruth_x = reshape(repmat(tempx,[Nreps 1]),[Ncfg 1]);
groundtruth_y = reshape(repmat(tempy,[Nreps 1]),[Ncfg 1]);
groundtruth_pola = parameters.pola * ones(Ncfg,1);
groundtruth_azim = parameters.azim * ones(Ncfg,1);
groundtruth = [groundtruth_x, groundtruth_y, groundtruth_pola, groundtruth_azim]';
allmus = reshape(repmat(allmus,[Nreps 1]),[parameters.M+1 Ncfg]);

end

