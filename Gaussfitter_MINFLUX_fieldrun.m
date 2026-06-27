% This script is for simulation of MINFLUX localization, using a vector
% douhgnut PSF as ground truth and an effective Gaussian PSF model in the
% fit. A Levenberg-Marquardt optimizer is used to do MLE.
% 
% copyright Sjoerd Stallinga, TU Delft, 2025

close all
clear all

doughnut_positioning = '_vec_doublecircle_Nxy21_Nph10000_Nreps50_initvalue_x0y0approx_correctalpha'; %
% '_circular'
% '_hexagonal'
% '_doublecircle2xR' (offsetted)
% '_doublecircle1xR' (for sanity check)
% '_vec_doublecircle2xR' (vectorial)
% 'trueinittestrun' (for testing with true initial values of orientation) (500 photons)
% _vec_doublecircle2xR_testrun_lessdata (10000, Nreps = 50, Nxy = 11)
% _vec_doublecircle2xR_Nph500 (500 photons, Nreps = 50, Nxy = 11)
% _vec_doublecircle2xR_Nph10000_initvalues' (10000 photons, Nreps = 50, Nxy = 11, with initial values) 'vectorial_fixed_tilted_azim45'
% '_vec_doublecircle2xR_Nph10000_Nxy21' (10000 photons, Nreps = 50, Nxy = 21, with initial values) 'vectorial_fixed_tilted_azim45'
% '_vec_doublecircle2xR_Nph10000_Nxy21_realinitvalues'
% '_vec_doublecircle2xR_Nph10000_Nxy21_realinitvalues_ang' (real initial values of pola and azim, for testing purposes)
% '_vec_doublecircle2xR_Nph10000_coarsegrid' (10000 photons, Nreps = 50, Nxy = 21, with coarse grid search for initial values) 'vectorial_fixed_tilted_azim60'
% '_vec_doublecircle_Nxy11_initvalue_harmonics' (10000 photons, Nreps = 50, Nxy = 11, with initial values from harmonic decomposition) 'vectorial_fixed_tilted_azim60'
% '_vec_doublecircle_Nxy11_initvalue_harmonics2' (10000 photons, Nreps = 50, Nxy = 11, with initial values from harmonic decomposition, accounting for leakage)
% '_vec_doublecircle_Nxy11_initvalue_x0y0approx'
% '_vec_doublecircle_Nxy11_Nph500_initvalue_x0y0approx'
% '_vec_doublecircle_Nxy11_Nph500_initvalue_harmonics'
% '_vec_doublecircle_Nxy11_Nph500_initvalue_x0y0approx_withcorrectxy' -> to check if my approximation would work without gain bias
% '_vec_doublecircle_Nxy21_Nph10000_Nreps200_initvalue_x0y0approx_correctalphabeta'
% '_vec_doublehexagon_Nxy11'
% '_vec_doublecircle_Nxy21_Nph10000_Nreps50_initvalue_x0y0approx_correctalpha'
% '_vec_doublecircle_Nxy21_Nph10000_initvalue_x0y0approx'

% Note that 2xR means that L2 is 1/2 * L1 here
% Note that 0_8xR means that L2 = 0.8 * L1 here

% loop over all simulation cases
all_simulation_cases = { ...'groundtruthmodel_Gaussian','vectorial_free_nominal',...
... 'vectorial_free_astigmatism_horver','vectorial_free_astigmatism_diag',...
... 'vectorial_free_coma_hor','vectorial_free_coma_ver',...
... 'vectorial_free_sphericalaberration',...
... 'vectorial_fixed_lateral_azim0','vectorial_fixed_lateral_azim45','vectorial_fixed_lateral_azim90'... ,'vectorial_fixed_lateral_azim60'
... 'vectorial_fixed_tilted_azim0','vectorial_fixed_tilted_azim45','vectorial_fixed_tilted_azim90'... ,'vectorial_fixed_tilted_azim60'
... 'vectorial_fixed_axial'};
... 'vectorial_fixed_tilted_azim0'
... 'vectorial_fixed_tilted_azim60'
'vectorial_fixed_lateral_azim0'
}';
for jsimcase = 1:numel(all_simulation_cases)
  simulation_case = all_simulation_cases{jsimcase};
  
% set parameters
parameters_broadcast = set_parameters_minfluxfitter;

% define simulation cases
% simulation_case = 'groundtruthmodel_Gaussian';
% simulation_case = 'vectorial_free_nominal';
% simulation_case = 'vectorial_free_astigmatism_horver';
% simulation_case = 'vectorial_free_astigmatism_diag';
% simulation_case = 'vectorial_free_coma_hor';
% simulation_case = 'vectorial_free_coma_ver';
% simulation_case = 'vectorial_free_sphericalaberration';
% simulation_case = 'vectorial_fixed_lateral_azim0';
% simulation_case = 'vectorial_fixed_lateral_azim45';
% simulation_case = 'vectorial_fixed_lateral_azim60';
% simulation_case = 'vectorial_fixed_lateral_azim90';
% simulation_case = 'vectorial_fixed_tilted_azim0';
% simulation_case = 'vectorial_fixed_tilted_azim45';
% simulation_case = 'vectorial_fixed_tilted_azim60';
% simulation_case = 'vectorial_fixed_tilted_azim90';
% simulation_case = 'vectorial_fixed_axial';

switch simulation_case
  case 'groundtruthmodel_Gaussian'
    parameters_broadcast.groundtruthmodel = 'Gaussian'; % assumed ground truth PSF model
  case 'vectorial_free_nominal'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'free';
  case 'vectorial_free_astigmatism_horver'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'free';
    parameters_broadcast.aberrations = [2,2,0.036];
    parameters_broadcast.aberrations(:,3) =  parameters_broadcast.aberrations(:,3)*parameters_broadcast.lambda;
  case 'vectorial_free_astigmatism_diag'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'free';
    parameters_broadcast.aberrations = [2,-2,0.036];
    parameters_broadcast.aberrations(:,3) =  parameters_broadcast.aberrations(:,3)*parameters_broadcast.lambda;
  case 'vectorial_free_coma_hor'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'free';
    parameters_broadcast.aberrations = [3,1,0.036];
    parameters_broadcast.aberrations(:,3) =  parameters_broadcast.aberrations(:,3)*parameters_broadcast.lambda;
  case 'vectorial_free_coma_ver'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'free';
    parameters_broadcast.aberrations = [3,-1,0.036];
    parameters_broadcast.aberrations(:,3) =  parameters_broadcast.aberrations(:,3)*parameters_broadcast.lambda;
  case 'vectorial_free_sphericalaberration'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'free';
    parameters_broadcast.aberrations = [4,0,0.036];
    parameters_broadcast.aberrations(:,3) =  parameters_broadcast.aberrations(:,3)*parameters_broadcast.lambda;
  case 'vectorial_fixed_lateral_azim0'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 90.0*pi/180;
    parameters_broadcast.azim = 0.0*pi/180;
  case 'vectorial_fixed_lateral_azim45'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 90.0*pi/180;
    parameters_broadcast.azim = 45.0*pi/180;
  case 'vectorial_fixed_lateral_azim60'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 90.0*pi/180;
    parameters_broadcast.azim = 60.0*pi/180;
  case 'vectorial_fixed_lateral_azim90'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 90.0*pi/180;
    parameters_broadcast.azim = 90.0*pi/180;
  case 'vectorial_fixed_tilted_azim0'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 45.0*pi/180;
    parameters_broadcast.azim = 0.0*pi/180;
  case 'vectorial_fixed_tilted_azim60'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 45.0*pi/180;
    parameters_broadcast.azim = 60.0*pi/180;
  case 'vectorial_fixed_tilted_azim45'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 45.0*pi/180;
    parameters_broadcast.azim = 45.0*pi/180;
  case 'vectorial_fixed_tilted_azim90'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 45.0*pi/180;
    parameters_broadcast.azim = 90.0*pi/180;
  case 'vectorial_fixed_axial'
    parameters_broadcast.groundtruthmodel = 'vectorial'; % assumed ground truth PSF model
    parameters_broadcast.dipoletype = 'fixed';
    parameters_broadcast.pola = 0.0*pi/180;
    parameters_broadcast.azim = 0.0*pi/180;
end

% save data to .mat-file
storeresults = 1;
mydatadir = strcat(pwd, '/'); % or any other path of your choosing
simulation_case = strcat(simulation_case,doughnut_positioning); % for testing hexagonal TCP
casename = strcat('fitdata/',num2str(simulation_case));

% Ninst different ground truth x/y/z/lambda, 
% Nrep different noise realizations per random ground truth instance.
Ninst = 1;
Nreps = 50; % Set to 50 instead of 200 for time saving purposes
Ncfg = Nreps*Ninst;
parameters_broadcast.Ncfg = Ncfg;

% # steps in loop over photon count, min/max photon count
Nsteps = 1;
Nphotonsmin = 10000;
Nphotonsmax = 10000; % For testing purposes
parameters_broadcast.backgroundphotoncount = 5;

showinitialvalues = 0; % plot initial estimates of fit parameters
showconvergence = 0; % monitor convergence of the fits
showresults = 0; % show results of fits

% parameters MLE-fit: max # of iterations, tolerance limit for
% the stopping criterion, the assumed read noise variance, the optimizer
% type, and use of parfor/for
parameters_broadcast.Nitermax = 25;
parameters_broadcast.tollim = 1e-5;
parameters_broadcast.varfit = 0;
parameters_broadcast.optmethod = 'levenbergmarquardt';
% parameters_broadcast.optmethod = 'newtonraphson';
parameters_broadcast.runinserial = 0;

% precompute pupil matrix once; cache so callers skip recomputing it each iteration
[~,~,wavevector_cached,~,~,PupilMatrix_cached] = get_pupil_matrix(parameters_broadcast);
parameters_broadcast.wavevector  = wavevector_cached;
parameters_broadcast.PupilMatrix = PupilMatrix_cached;

% loop over ground truth positions in LxL area
Nxy = 21; % From 21 to 11
allxy_groundtruth = linspace(-parameters_broadcast.Lpar/2,parameters_broadcast.Lpar/2,Nxy);

% parallel computing settings
Kinstparmin = 12; % minimum size parfor loop
if Nxy^2>Kinstparmin
  numworkersarg = Inf;
  p = gcp('nocreate');
  if isempty(p)
    myparpool = parpool;
  end
else
  numworkersarg = 0;
end

parfor (iixy = 1:Nxy^2,numworkersarg)
  iiy = ceil(iixy/Nxy);
  iix = iixy-(iiy-1)*Nxy;
  disp(strcat('iix=',num2str(iix),', iiy=',num2str(iiy)'))
  parameters = parameters_broadcast; % copy of input parameters struct per worker

% generate expected photon count instances for random ground truth values 
% for x, y.

fprintf('... generating ground truth instances\n')

parameters.x0center = allxy_groundtruth(iix); % nominal ground truth x-position
parameters.y0center = allxy_groundtruth(iiy); % nominal ground truth y-position
% parameters.x0center = -0.05*parameters.Lpar; % nominal ground truth x-position
% parameters.y0center = 0.25*parameters.Lpar; % nominal ground truth y-position
parameters.xyspread = 0.0*parameters.Lpar; % spread ground truth positions around nominal xy-position

[groundtruth,allmus] = generate_groundtruth_mus(Ninst,Nreps,parameters);


% ----


% generate noisy images and do an MLE fit

fprintf('... start fitting noisy instances with PSF model\n')

% loop over photon count
Nphotonsall = logspace(log(Nphotonsmin)/log(10),log(Nphotonsmax)/log(10),Nsteps);

% initialization of arrays for storing the key results of the fits
thetastoreall = zeros(parameters.numparams,Ncfg,parameters.Nitermax+1,Nsteps);
thetameanmeanall = zeros(parameters.numparams,Nsteps);
thetameanstdall = zeros(parameters.numparams,Nsteps);
thetastdmeanall = zeros(parameters.numparams,Nsteps);
theta0meanmeanall = zeros(parameters.numparams,Nsteps);
theta0meanstdall = zeros(parameters.numparams,Nsteps);
theta0stdmeanall = zeros(parameters.numparams,Nsteps);
CRLBstoreall = zeros(parameters.numparams,Ncfg,Nsteps);
CRLBmedianall = zeros(parameters.numparams,Nsteps);
CRLBmeanall = zeros(parameters.numparams,Nsteps);
outliersall = zeros(Ncfg,Nsteps);
avnumitersall = zeros(1,Nsteps);
stdnumitersall = zeros(1,Nsteps);
ttstore = zeros(1,Nsteps);

bgtrue = parameters.backgroundphotoncount;

for jph = 1:Nsteps
  
% generate noisy images of the PSF instances
Nphtrue = Nphotonsall(jph);
parameters.signalphotoncount = Nphtrue;
readnoisestd = parameters.readnoisestd;
alldata = poissrnd(Nphtrue*allmus+bgtrue); % compute and add Poisson shot noise
readnoise = readnoisestd*randn(size(alldata)); % compute Gaussian readout noise
alldata = alldata+readnoise; % add Gaussian readout noise to simulated ROIs

% make MLE fit, the function localization.m contains the optimization
% scheme using the LM-algorithm, as well as the initial value estimations
% to speed up convergence
tic
[thetastore,meritstore,Hessianstore,numiters] = localization(alldata,parameters);
avnumitersall(jph) = mean(numiters); % mean #iterations to convergence
stdnumitersall(jph) = std(numiters); % std # iterations to convergence
thetainit = squeeze(thetastore(:,:,1)); % initial/starting value of fit parameters

thetafinal = squeeze(thetastore(:,:,end)); % final/converged value of fit parameters
tt = toc;
fprintf('time for %i configurations = %5.2f sec\n',Ncfg,tt)
ttstore(jph) = tt/Ncfg; % computation time per fit

% Fisher-matrix and CRLB computation, and evaluation of chi-square
[Fisherstore,CRLBstore,chisquarestore] = get_fitmetrics(thetafinal,alldata,parameters);

% subtract ground truth values of x/y and pola/azim
maxspar = parameters.numparams-2; % # fit parameters other than Nph and bg
Nphindex = parameters.numparams-1;
bgindex = parameters.numparams;
for jm = 1:maxspar
  thetafinal(jm,:) = thetafinal(jm,:)-groundtruth(jm,:);
  thetainit(jm,:) = thetainit(jm,:)-groundtruth(jm,:);
end

% outlier removal based on found x/y position and on failed convergence
% within max. # iterations and on statistics of maximum log-likelihood
outliers = get_outliers(thetafinal,numiters,meritstore,parameters);

% average over random instances, both over repeated instances (same ground
% truth, different noise realizations) and over instances (different ground
% truths)
if (Nreps>1)&(Ninst>1)
  thetafinal = reshape(thetafinal,[parameters.numparams Nreps Ninst]);
  thetainit = reshape(thetainit,[parameters.numparams Nreps Ninst]);
  CRLBstore = reshape(CRLBstore,[parameters.numparams Nreps Ninst]);
  outliers = squeeze(reshape(outliers,[1 Nreps Ninst]));
  thetafinal_mean_reps = zeros(parameters.numparams,Ninst);
  thetafinal_std_reps = zeros(parameters.numparams,Ninst);
  thetainit_mean_reps = zeros(parameters.numparams,Ninst);
  thetainit_std_reps = zeros(parameters.numparams,Ninst);
  CRLB_mean_reps = zeros(parameters.numparams,Ninst);
  CRLB_median_reps = zeros(parameters.numparams,Ninst);
  for jinst = 1:Ninst
    thetafinal_mean_reps(:,jinst) = squeeze(mean(thetafinal(:,~outliers(:,jinst),jinst),2));
    thetafinal_std_reps(:,jinst) = squeeze(std(thetafinal(:,~outliers(:,jinst),jinst),[],2));
    thetainit_mean_reps(:,jinst) = squeeze(mean(thetainit(:,~outliers(:,jinst),jinst),2));
    thetainit_std_reps(:,jinst) = squeeze(std(thetainit(:,~outliers(:,jinst),jinst),[],2));
    CRLB_mean_reps(:,jinst) = squeeze(mean(CRLBstore(:,~outliers(:,jinst),jinst),2));
    CRLB_median_reps(:,jinst) = squeeze(median(CRLBstore(:,~outliers(:,jinst),jinst),2));
  end
  thetafinal_mean_reps_mean_inst = squeeze(mean(thetafinal_mean_reps,2)); % mean over repeated instances, mean over instances
  thetafinal_mean_reps_std_inst = squeeze(std(thetafinal_mean_reps,[],2)); % mean over repeated instances, mean over instances
  thetafinal_std_reps_mean_inst = squeeze(mean(thetafinal_std_reps,2)); % std over repeated instances, mean over instances
  thetafinal_std_reps_std_inst = squeeze(std(thetafinal_std_reps,[],2)); % std over repeated instances, std over instances
  thetainit_mean_reps_mean_inst = squeeze(mean(thetainit_mean_reps,2)); % mean over repeated instances, mean over instances
  thetainit_mean_reps_std_inst = squeeze(std(thetainit_mean_reps,[],2)); % mean over repeated instances, std over instances
  thetainit_std_reps_mean_inst = squeeze(mean(thetainit_std_reps,2)); % std over repeated instances, mean over instances
  thetainit_std_reps_std_inst = squeeze(std(thetainit_std_reps,[],2)); % std over repeated instances, std over instances
  CRLB_mean_reps_mean_inst = squeeze(mean(CRLB_mean_reps,2)); % mean over repeated instances, mean over instances
  CRLB_median_reps_median_inst = squeeze(median(CRLB_median_reps,2)); % median over repeated instances, median over instances
  thetafinal = reshape(thetafinal,[parameters.numparams Ncfg]);
  thetainit = reshape(thetainit,[parameters.numparams Ncfg]);
  outliers = reshape(outliers,[1 Ncfg]);
  CRLBstore = reshape(CRLBstore,[parameters.numparams Ncfg]);
else
  thetafinal_mean_reps_mean_inst = mean(thetafinal(:,~outliers),2); % mean of fitted parameters
  thetafinal_mean_reps_std_inst = 0*thetafinal_mean_reps_mean_inst; % dummy value, not meaningful in these cases
  thetafinal_std_reps_mean_inst = std(thetafinal(:,~outliers),1,2); % std of fitted parameters
  thetainit_mean_reps_mean_inst = mean(thetainit(:,~outliers),2); % mean of initial estimate fit parameters
  thetainit_mean_reps_std_inst = 0*thetainit_mean_reps_mean_inst; % dummy value, not meaningful in these cases
  thetainit_std_reps_mean_inst = std(thetainit(:,~outliers),1,2); % std of initial estimate fit parameters
  % thetastd(Nphindex) = std(thetafinal(Nphindex,~outliers)-Nphtrue,1,2); 
  % thetastd(bgindex) = std(thetafinal(bgindex,~outliers)-bgtrue,1,2);
  CRLB_mean_reps_mean_inst = mean(CRLBstore(:,~outliers),2); % mean of CRLB for fitted parameters
  CRLB_median_reps_median_inst = median(CRLBstore(:,~outliers),2); % median of CRLB for fitted parameters
end

% store values in arrays
thetastoreall(:,:,:,jph) = thetastore;
thetameanmeanall(:,jph) = thetafinal_mean_reps_mean_inst;
thetameanstdall(:,jph) = thetafinal_mean_reps_std_inst;
thetastdmeanall(:,jph) = thetafinal_std_reps_mean_inst;
theta0meanmeanall(:,jph) = thetainit_mean_reps_mean_inst;
theta0meanstdall(:,jph) = thetainit_mean_reps_std_inst;
theta0stdmeanall(:,jph) = thetainit_std_reps_mean_inst;
CRLBstoreall(:,:,jph) = CRLBstore;
CRLBmeanall(:,jph) = CRLB_mean_reps_mean_inst;
CRLBmedianall(:,jph) = CRLB_median_reps_median_inst;
outliersall(:,jph) = outliers;

% define y-axis plot labels depending on fitmodel
[ylabels,yerrorlabels,ystdlabels] = get_plotlabels(parameters);

% scatter plot of initial value estimates
if showinitialvalues
  plot_initialvalues(groundtruth,thetainit,parameters)
end

% monitor convergence of iterative procedure
if showconvergence
  plot_fitconvergence(numiters,meritstore,outliers,thetastore,CRLB_median_reps_median_inst,...
    groundtruth,ylabels,parameters)
end

% scatter plot fit results
if showresults
  plot_fitresults(thetainit,thetafinal,outliers,thetafinal_mean_reps_mean_inst,thetafinal_std_reps_mean_inst,...
    groundtruth,Nphtrue,bgtrue,Nphindex,bgindex,yerrorlabels,parameters)
end

end

% fit errors and fit speed as a function of photon count
if Nsteps>1
  plot_error_photoncount(Nphotonsall,Nphotonsmin,Nphotonsmax,thetastdmeanall,...
    CRLBmedianall,ttstore,avnumitersall,stdnumitersall,ystdlabels,parameters)
end

% save data
if storeresults
  savefilename = strcat(mydatadir,casename,'_iix',num2str(iix),'_iiy', num2str(iiy),'.mat');
  stemp = struct('parameters',parameters,'allmus',allmus,'alldata',alldata,...
    'Nphotonsall',Nphotonsall,'thetastoreall',thetastoreall,'thetameanmeanall',thetameanmeanall,...
    'thetameanstdall',thetameanstdall,'thetastdmeanall',thetastdmeanall,...
    'theta0meanmeanall',theta0meanmeanall,'theta0meanstdall',theta0meanstdall,...
    'theta0stdmeanall',theta0stdmeanall,'CRLBstoreall',CRLBstoreall,...
    'CRLBmedianall',CRLBmedianall,'CRLBmeanall',CRLBmeanall,...
    'avnumitersall',avnumitersall,'stdnumitersall',stdnumitersall,...
    'outliersall',outliersall);
  save(savefilename,'-fromstruct',stemp);
end

end

end