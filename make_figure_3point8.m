% This script makes a 2x2 bias/variance comparison plot for a single
% MINFLUX fitting simulation case, comparing two initializations for the
% vectorial fit.
%
% Columns: standard alpha init      | corrected alpha init
% Rows:    bias estimate (B_x,B_y)  | localization uncertainty (sigma_xy)
%
% copyright Pim Meekel, TU Delft, 2026

clear all
close all

% ============================================================
% settings
% ============================================================
base_case = 'vectorial_fixed_lateral_azim0';
pollabel = '{\alpha}={\pi}/2';
azilabel = '{\beta}=0';

% two runs to compare side by side: standard vs. corrected alpha init
run_suffixes = {'_vec_doublecircle_Nxy21_Nph10000_initvalue_x0y0approx',...
                 '_vec_doublecircle_Nxy21_Nph10000_Nreps50_initvalue_x0y0approx_correctalpha'};
run_labels = {'standard initialization','correct \alpha initialization'};
Nruns = numel(run_suffixes);

mydatadir = strcat(pwd,'/'); % path to directory where .mat files are stored as outcome of the simulation scripts

% set # instances
Nxy = 21;

% set parameters
parameters = set_parameters_minfluxfitter;
Lpar = parameters.Lpar;

% coordinates and masks for drawing
allxy_groundtruth = linspace(-Lpar/2,Lpar/2,Nxy);
[XX,YY] = meshgrid(allxy_groundtruth,allxy_groundtruth);
Lparmask = double(sqrt(XX.^2+YY.^2)<=1.0*(1+1/Nxy)*Lpar/2);
Nxy_quiver = 10;
inds_quiver = round(1:(Nxy-1)/Nxy_quiver:Nxy);

% ============================================================
% load and process data for both runs being compared
% ============================================================
xall_mean = cell(1,Nruns);
yall_mean = cell(1,Nruns);
locunc_xy = cell(1,Nruns);
bias_xy = cell(1,Nruns);
bias_xy_max = zeros(1,Nruns);
locunc_xy_min = zeros(1,Nruns);
locunc_xy_max = zeros(1,Nruns);

for jrun = 1:Nruns

    simulation_case = strcat(base_case,run_suffixes{jrun});
    casename = strcat('fitdata/',num2str(simulation_case));

    % initialize arrays and loop over ROI
    xall_mean_run = zeros(Nxy,Nxy);
    xall_std_run = zeros(Nxy,Nxy);
    yall_mean_run = zeros(Nxy,Nxy);
    yall_std_run = zeros(Nxy,Nxy);
    for iix = 1:Nxy
      for iiy = 1:Nxy

        % load data
        loadfilename = strcat(mydatadir,casename,'_iix',num2str(iix),'_iiy', num2str(iiy),'.mat');
        load(loadfilename,'parameters','allmus','alldata','Nphotonsall',...
        'thetastoreall','thetameanmeanall','thetameanstdall','thetastdmeanall',...
        'theta0meanmeanall','theta0meanstdall','theta0stdmeanall',...
        'CRLBstoreall','CRLBmedianall','CRLBmeanall',...
        'avnumitersall','stdnumitersall','outliersall');

        % place data in arrays
        xall_mean_run(iix,iiy) = thetameanmeanall(1);
        xall_std_run(iix,iiy) = thetastdmeanall(1);
        yall_mean_run(iix,iiy) = thetameanmeanall(2);
        yall_std_run(iix,iiy) = thetastdmeanall(2);
      end
    end

    % compute xy averages for this run
    locunc_xy_run = sqrt((xall_std_run.^2+yall_std_run.^2)/2);
    bias_xy_run = sqrt(xall_mean_run.^2+yall_mean_run.^2);

    % min/max before masking, used for shared colour limits below
    locunc_xy_min(jrun) = min(locunc_xy_run(:));
    locunc_xy_max(jrun) = max(locunc_xy_run(:));
    bias_xy_max(jrun) = max(bias_xy_run(:));

    % set values to zero outside masked area
    locunc_xy_run(~Lparmask) = 0;
    bias_xy_run(~Lparmask) = 0;

    xall_mean{jrun} = xall_mean_run;
    yall_mean{jrun} = yall_mean_run;
    locunc_xy{jrun} = locunc_xy_run;
    bias_xy{jrun} = bias_xy_run;

end

% shared colour limits: bias row uses one scale, sigma row uses another
clims_bias = [0, 0.1*ceil(max(bias_xy_max)/0.1)];
clims_sigma = [0.1*floor(min(locunc_xy_min)/0.1), 0.1*ceil(max(locunc_xy_max)/0.1)];

% ============================================================
% create 2x2 figure: columns = runs (standard / corrected alpha init),
% rows = bias / sigma
% ============================================================
panellabels = {'a','b','c','d'};
jpanel = 1;

ffig = figure('Position',[100 100 850 820]);
tiledlayout(2,Nruns,'TileSpacing','compact','Padding','compact')

% ---- row 1: bias B_x,B_y, one tile per run ----
for jrun = 1:Nruns

    nexttile
    hold on
    imagesc(allxy_groundtruth,allxy_groundtruth,bias_xy{jrun})
    clim(clims_bias)
    allphi = linspace(0,2*pi,150);
    plot(Lpar/2*cos(allphi),Lpar/2*sin(allphi),'k--')
    XX_draw = XX;
    XX_draw(~Lparmask) = NaN;
    XX_draw = XX_draw(inds_quiver,inds_quiver);
    YY_draw = YY;
    YY_draw(~Lparmask) = NaN;
    YY_draw = YY_draw(inds_quiver,inds_quiver);
    xall_mean_draw = xall_mean{jrun};
    xall_mean_draw(~Lparmask) = NaN;
    xall_mean_draw = xall_mean_draw(inds_quiver,inds_quiver);
    yall_mean_draw = yall_mean{jrun};
    yall_mean_draw(~Lparmask) = NaN;
    yall_mean_draw = yall_mean_draw(inds_quiver,inds_quiver);
    magfactor = 15;
    quiver(XX_draw,YY_draw,magfactor*yall_mean_draw,magfactor*xall_mean_draw,'r')
    xlim([-Lpar/2,Lpar/2])
    ylim([-Lpar/2,Lpar/2])
    alpha(Lparmask)
    if jrun==Nruns % one shared colour bar for the bias row, on the rightmost tile
      hc = colorbar;
      hc.FontSize = 10;
    end
    axis image
    axis off
    ttit = title(strcat(run_labels{jrun},': estimate (B_{x},B_{y})'));
    ttit.FontSize = 12;
    if jrun==1 % orientation label only needs to appear once per row
      ttext = text(120,10.0,pollabel);
      ttext.FontSize = 14;
      ttext.HorizontalAlignment = 'center';
      ttext.FontWeight = 'bold';
      ttext = text(120,-10.0,azilabel);
      ttext.FontSize = 12;
      ttext.HorizontalAlignment = 'center';
      ttext.FontWeight = 'bold';
    end
    ttext = text(-55.0,55.0,panellabels{jpanel});
    jpanel = jpanel+1;
    ttext.FontSize = 12;
    ttext.HorizontalAlignment = 'center';

end

% ---- row 2: sigma_xy, one tile per run ----
for jrun = 1:Nruns

    nexttile
    hold on
    imagesc(allxy_groundtruth,allxy_groundtruth,locunc_xy{jrun})
    clim(clims_sigma)
    plot(parameters.Ydoughnut,parameters.Xdoughnut,'r*','MarkerSize',10)
    allphi = linspace(0,2*pi,150);
    plot(Lpar/2*cos(allphi),Lpar/2*sin(allphi),'k--')
    xlim([-Lpar/2,Lpar/2])
    ylim([-Lpar/2,Lpar/2])
    alpha(Lparmask)
    if jrun==Nruns % one shared colour bar for the sigma row, on the rightmost tile
      hc = colorbar;
      hc.FontSize = 10;
    end
    axis image
    axis off
    ttit = title(strcat(run_labels{jrun},': {\sigma}_{xy}'));
    ttit.FontSize = 12;
    ttext = text(-55.0,55.0,panellabels{jpanel});
    jpanel = jpanel+1;
    ttext.FontSize = 12;
    ttext.HorizontalAlignment = 'center';

end

% saveas(ffig,'figure_bias_variance_alphacompare_2x2.png')
% saveas(ffig,'figure_bias_variance_alphacompare_2x2.svg')