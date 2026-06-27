% This script is for making bias/variance plots of MINFLUX fitting
% simulation.
%
% copyright Pim Meekel, TU Delft, 2026

clear all
close all

% set simulation cases
allsimulation_cases = {'vectorial_fixed_lateral_azim0','vectorial_fixed_lateral_azim45','vectorial_fixed_lateral_azim90',...
                       'vectorial_fixed_tilted_azim0','vectorial_fixed_tilted_azim45','vectorial_fixed_tilted_azim90',...
                       'vectorial_fixed_axial'};

% two runs to compare side by side, sharing the same file-naming pattern
% except for the PSF-model tag
run_suffixes = {'_hexagonal',...
                '_vec_doublecircle_Nxy21_Nph500_initvalue_x0y0approx'};
run_labels = {'Gaussian','vectorial'};
Nruns = numel(run_suffixes);

allpanellabels = {{'a_{1}','a_{2}','a_{3}','a_{4}'},{'b_{1}','b_{2}','b_{3}','b_{4}'},...
                  {'c_{1}','c_{2}','c_{3}','c_{4}'},{'d_{1}','d_{2}','d_{3}','d_{4}'},...
                  {'e_{1}','e_{2}','e_{3}','e_{4}'},{'f_{1}','f_{2}','f_{3}','f_{4}'},...
                  {'g_{1}','g_{2}','g_{3}','g_{4}'}};
allpollabels = {'{\alpha}={\pi}/2','{\alpha}={\pi}/2','{\alpha}={\pi}/2',...
                '{\alpha}={\pi}/4','{\alpha}={\pi}/4','{\alpha}={\pi}/4','{\alpha}=0'};
allazilabels = {'{\beta}=0','{\beta}={\pi}/4','{\beta}={\pi}/2',...
                '{\beta}=0','{\beta}={\pi}/4','{\beta}={\pi}/2','N.A.'};
mydatadir = strcat(pwd,'/');

% set # instances
Nxy = 21;

% set parameters
parameters = set_parameters_minfluxfitter;
numparams = parameters.numparams;
Lpar = parameters.Lpar;

% ── Hardcoded hexagonal probe positions (Gaussian run, 6 pts on L1 circle) ──
% Same coordinate convention as plot(parameters.Ydoughnut, parameters.Xdoughnut):
%   first argument  = Ydoughnut → horizontal axis
%   second argument = Xdoughnut → vertical axis
% Starting angle pi/2 puts the first point at 12 o'clock; adjust if needed.
phi_hex   = pi/2 + (0:5) * (pi/3);           % 6 equally spaced angles
Y_hex_pos = (Lpar/2) * cos(phi_hex);          % horizontal coords in plot
Y_hex_pos = [Y_hex_pos, 0];  % add center point
X_hex_pos = (Lpar/2) * sin(phi_hex);          % vertical   coords in plot
X_hex_pos = [X_hex_pos, 0];  % add center point

% coordinates and masks for drawing
allxy_groundtruth = linspace(-Lpar/2,Lpar/2,Nxy);
[XX,YY] = meshgrid(allxy_groundtruth,allxy_groundtruth);
Lparmask = double(sqrt(XX.^2+YY.^2)<=1.0*(1+1/Nxy)*Lpar/2);
Nxy_quiver = 10;
inds_quiver = round(1:(Nxy-1)/Nxy_quiver:Nxy);

% create figure
numcases = numel(allsimulation_cases);
ffig = figure('Position',[64 32 2040 (7/5)*920]);
tiledlayout(numcases,2*Nruns,'TileSpacing','compact','Padding','compact')

% loop over cases to extract data
for jcase = 1:numcases
  base_case = allsimulation_cases{jcase};
  panellabels = allpanellabels{jcase};
  jpanel = 1;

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

    xall_mean_run = zeros(Nxy,Nxy);
    xall_std_run  = zeros(Nxy,Nxy);
    yall_mean_run = zeros(Nxy,Nxy);
    yall_std_run  = zeros(Nxy,Nxy);
    for iix = 1:Nxy
      for iiy = 1:Nxy
        loadfilename = strcat(mydatadir,casename,'_iix',num2str(iix),'_iiy', num2str(iiy),'.mat');
        load(loadfilename,'parameters','allmus','alldata','Nphotonsall',...
        'thetastoreall','thetameanmeanall','thetameanstdall','thetastdmeanall',...
        'theta0meanmeanall','theta0meanstdall','theta0stdmeanall',...
        'CRLBstoreall','CRLBmedianall','CRLBmeanall',...
        'avnumitersall','stdnumitersall','outliersall');

        xall_mean_run(iix,iiy) = thetameanmeanall(1);
        xall_std_run(iix,iiy)  = thetastdmeanall(1);
        yall_mean_run(iix,iiy) = thetameanmeanall(2);
        yall_std_run(iix,iiy)  = thetastdmeanall(2);
      end
    end

    locunc_xy_run = sqrt((xall_std_run.^2+yall_std_run.^2)/2);
    bias_xy_run   = sqrt(xall_mean_run.^2+yall_mean_run.^2);

    locunc_xy_min(jrun) = min(locunc_xy_run(:));
    locunc_xy_max(jrun) = max(locunc_xy_run(:));
    bias_xy_max(jrun)   = max(bias_xy_run(:));

    locunc_xy_run(~Lparmask) = 0;
    bias_xy_run(~Lparmask)   = 0;

    xall_mean{jrun} = xall_mean_run;
    yall_mean{jrun} = yall_mean_run;
    locunc_xy{jrun} = locunc_xy_run;
    bias_xy{jrun}   = bias_xy_run;

  end

  clims_bias  = [0, 0.1*ceil(max(bias_xy_max)/0.1)];
  clims_sigma = [0.1*floor(min(locunc_xy_min)/0.1), 0.1*ceil(max(locunc_xy_max)/0.1)];

  % ============================================================
  % bias columns
  % ============================================================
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
    if jrun==Nruns
      hc = colorbar;
      hc.FontSize = 10;
    end
    axis image
    axis off
    if jcase==1
      ttit = title(strcat(run_labels{jrun},': estimate (B_{x},B_{y})'));
      ttit.FontSize = 12;
    end
    if jrun==1
      if jcase~=numcases
        ttext = text(120,10.0,allpollabels{jcase});
      else
        ttext = text(120,0.0,allpollabels{jcase});
      end
      ttext.FontSize = 14;
      ttext.HorizontalAlignment = 'center';
      ttext.FontWeight = 'bold';
      if jcase~=numcases
        ttext = text(120,-10.0,allazilabels{jcase});
        ttext.FontSize = 12;
        ttext.HorizontalAlignment = 'center';
        ttext.FontWeight = 'bold';
      end
    end
    ttext = text(-55.0,55.0,panellabels{jpanel});
    jpanel = jpanel+1;
    ttext.FontSize = 12;
    ttext.HorizontalAlignment = 'center';

  end

  % ============================================================
  % sigma columns
  % ============================================================
  for jrun = 1:Nruns

    nexttile
    hold on
    imagesc(allxy_groundtruth,allxy_groundtruth,locunc_xy{jrun})
    clim(clims_sigma)

    % ── Probe position markers (only on first case row) ──────────────────
    if jcase == 1
      if jrun == 1
        % Gaussian run: hexagonal pattern – 6 evenly spaced points on L1
        plot(Y_hex_pos, X_hex_pos, 'r*', 'MarkerSize', 10)
      else
        % Vectorial run: positions come from parameters
        plot(parameters.Ydoughnut, parameters.Xdoughnut, 'r*', 'MarkerSize', 10)
      end
    end

    allphi = linspace(0,2*pi,150);
    plot(Lpar/2*cos(allphi),Lpar/2*sin(allphi),'k--')
    xlim([-Lpar/2,Lpar/2])
    ylim([-Lpar/2,Lpar/2])
    alpha(Lparmask)
    if jrun==Nruns
      hc = colorbar;
      hc.FontSize = 10;
    end
    axis image
    axis off
    if jcase==1
      ttit = title(strcat(run_labels{jrun},': {\sigma}_{xy}'));
      ttit.FontSize = 12;
    end
    ttext = text(-55.0,55.0,panellabels{jpanel});
    jpanel = jpanel+1;
    ttext.FontSize = 12;
    ttext.HorizontalAlignment = 'center';

  end

end

% saveas(ffig,'figure6.png')
% saveas(ffig,'figure6.svg')
% saveas(ffig,'figure7.png')
% saveas(ffig,'figure7.svg')