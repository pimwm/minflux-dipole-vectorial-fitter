function parameters = set_parameters_minfluxfitter
% This function sets all parameters for MINFLUX PSF calculations

% parameters: NA, refractive indices of medium, cover slip, immersion fluid,
% nominal value of immersion fluid refractive index matching objective lens
% design, nominal free working distance (in nm), distance image plane from
% cover slip (in nm), wavelength (in nm), emitter position (in nm) with
% z-position from image plane, spot footprint (in nm), axial range min/max
% (in nm), flag for axial range by z-position in medium or by z-stage
% position, sampling in pupil with, sampling in image plane, sampling in
% axial direction.
%
% copyright Sjoerd Stallinga, TU Delft, 2017

parameters.NA = 1.45;
parameters.refmed = 1.52;
parameters.refcov = 1.52;
parameters.refimm = 1.52;
parameters.refimmnom = parameters.refcov;
parameters.fwd = 140e3;
parameters.depth = 0;
parameters.lambda = 520.0;
parameters.xemit = 0.0;
parameters.yemit = 0.0;
parameters.zemit = 0.0;
parameters.Npupil = 128;
parameters.zrange = [0,0]; % restrict to 2D
% parameters.ztype = 'medium';
parameters.ztype = 'stage';
parameters.samplingdistance = 15;
parameters.Mx = 129;
parameters.My = 129;
parameters.Mz = 1; % restrict to 2D

parameters.xrange = parameters.samplingdistance*parameters.Mx/2;
parameters.yrange = parameters.samplingdistance*parameters.My/2;

% sanity check on position emitter w.r.t. cover slip
if strcmp(parameters.ztype,'stage')
  zcheck = parameters.depth+parameters.zemit;
end
if strcmp(parameters.ztype,'medium')
  zmin = parameters.zrange(1);
  zcheck = zmin+parameters.depth+parameters.zemit;
end
if (zcheck<0)
  fprintf('Warning! Emitter must be above the cover slip:\n')
  fprintf('Adjust parameter settings for physical results.\n')  
end

% sanity check on refractive index values
if (parameters.NA>parameters.refimm)
  fprintf('Warning! Refractive index immersion medium cannot be smaller than NA.\n')
end
if (parameters.NA>parameters.refcov)
  fprintf('Warning! Refractive index cover slip cannot be smaller than NA.\n')
end

% aberrations (Zernike orders [n1,m1,A1,n2,m2,A2,...] with n1,n2,... the
% radial orders, m1,m2,... the azimuthal orders, and A1,A2,... the Zernike
% coefficients in lambda rms, so 0.072 means diffraction limit)
parameters.aberrations = [2,0,-0.0; 2,2,0.0; 2,-2,0.0; 3,1,0.0; 3,-1,0.0; 4,0,0.0];
parameters.aberrations(:,3) =  parameters.aberrations(:,3)*parameters.lambda;

% parameters needed for fixed dipole PSF only: emitter/absorber dipole
% orientation (characterized by angles pola and azim).
parameters.dipoletype = 'free';
% parameters.dipoletype = 'fixed';
parameters.pola = 0.0*pi/180;
parameters.azim = 0.0*pi/180;

% entrance polarization parameters, fix this to values for circular polarization
parameters.alpha = 45.0*pi/180;
parameters.beta = -45.0*pi/180;

% assumed ground truth PSF model
% parameters.groundtruthmodel = 'Gaussian';
parameters.groundtruthmodel = 'vectorial';

% parameters relating to MINFLUX doughnut positions


% Code for one search circle
% parameters.Lpar = 100.0; % diameter search circle
% parameters.M = 6; % number of doughnut positions on the search circle
% parameters.angleoffset = 0.0*pi/180; % angle offset doughnut positions on the search circle
% Xdoughnut = (parameters.Lpar/2)*cos((0:(parameters.M-1))*2*pi/parameters.M-parameters.angleoffset); 
% parameters.Xdoughnut = [0; Xdoughnut']; % x-positions doughnut
% Ydoughnut = (parameters.Lpar/2)*sin((0:(parameters.M-1))*2*pi/parameters.M-parameters.angleoffset); 
% parameters.Ydoughnut = [0; Ydoughnut']; % y-positions doughnut
% % % ------

% Code for two search circles
% ------
parameters.Lpar = 100.0; % diameter search circle
parameters.M = 6; % number of doughnut positions on both search circles
parameters.angleoffset = 1/3*pi; % angle offset doughnut positions on the search circle
parameters.Lfactor = 0.5; % factor to scale diameter of second circle w.r.t. first circle
parameters.Lpar2 = parameters.Lfactor*parameters.Lpar; % diameter second search circle
%First circle
Xdoughnut1 = (parameters.Lpar/2)*cos((0:(0.5*parameters.M-1))*2*pi/(0.5*parameters.M));
Ydoughnut1 = (parameters.Lpar/2)*sin((0:(0.5*parameters.M-1))*2*pi/(0.5*parameters.M));

%Second circle
Xdoughnut2 = (parameters.Lpar2/2)*cos((0:(0.5*parameters.M-1))*2*pi/(0.5*parameters.M)-parameters.angleoffset);
Ydoughnut2 = (parameters.Lpar2/2)*sin((0:(0.5*parameters.M-1))*2*pi/(0.5*parameters.M)-parameters.angleoffset);

parameters.Xdoughnut = [0; Xdoughnut1'; Xdoughnut2']; % x-positions doughnut
parameters.Ydoughnut = [0; Ydoughnut1'; Ydoughnut2']; % y-positions doughnut

% ------

% Sorting the x-y positions, because for some weird reason that seems to matter
% angles = atan2(parameters.Ydoughnut(2:end), parameters.Xdoughnut(2:end));
% [~, sortidx] = sort(angles);
% parameters.Xdoughnut = [parameters.Xdoughnut(1); parameters.Xdoughnut(sortidx+1)];
% parameters.Ydoughnut = [parameters.Ydoughnut(1); parameters.Ydoughnut(sortidx+1)];

% parameters relating to Gaussian doughnut PSF model
% normalization factor applies to the case where the emitter is at the
% center of the MINFLUX search circle at (0,0)
parameters.sigfac = 0.28*parameters.lambda/parameters.NA;
parameters.amplitude = (8*parameters.sigfac^2/3/parameters.Lpar^2)*exp(parameters.Lpar^2/8/parameters.sigfac^2); 

% Fit model parameters: signal photon count, background photons/pixel, read
% noise variance for sCMOS camera's, fit model, output labels depending on
% fit model
parameters.signalphotoncount = 10000; % High photon count for testing
parameters.backgroundphotoncount = 5;
% parameters.readnoisevariance = 0;
parameters.readnoisestd = 0;

parameters.fitmodel = 'xy_pola_azim';
parameters.numparams = 6;
parameters.outputlabels = {'x','y','pola','azim','N_p_h','b_g'};
parameters.outputunits = {' nm',' nm',' ', ' ',' ',' '};
parameters.weightvector = [1 1 1 1 0 0];

% flag for making intermediate plots
parameters.debugmode = 0;

end

