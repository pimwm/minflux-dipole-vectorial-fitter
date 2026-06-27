% This script is for making bias/variance plots of MINFLUX fitting
% simulation.
% 
% copyright Pim Meekel, TU Delft, 2025

clear all
close all

% set simulation cases
allsimulation_cases = {'vectorial_fixed_lateral_azim0','vectorial_fixed_lateral_azim45','vectorial_fixed_lateral_azim90',...
                       'vectorial_fixed_tilted_azim0','vectorial_fixed_tilted_azim45','vectorial_fixed_tilted_azim90',...
                       'vectorial_fixed_axial'};

doughnut_positionings = {'_circular','_hexagonal', '_doublecircle2xR'}; % for testing hexagonal TCP
doughnut_labels = {'triangular','hexagonal', 'double circle'};
Ndough = numel(doughnut_positionings);

% one panel label per row, now that each case only has a single (bar chart) tile
panellabels = {'a','b','c','d','e','f','g'};

allpollabels = {'{\alpha}={\pi}/2','{\alpha}={\pi}/2','{\alpha}={\pi}/2',...
                '{\alpha}={\pi}/4','{\alpha}={\pi}/4','{\alpha}={\pi}/4','{\alpha}=0'};
allazilabels = {'{\beta}=0','{\beta}={\pi}/4','{\beta}={\pi}/2',...
                '{\beta}=0','{\beta}={\pi}/4','{\beta}={\pi}/2','N.A.'};
mydatadir = strcat(pwd,'/'); % path to directory where .mat files are stored as outcome of the simulation scripts

% set # instances
Nxy = 21;

% set parameters
parameters = set_parameters_minfluxfitter;
numparams = parameters.numparams;
Lpar = parameters.Lpar;

% coordinates and mask for the ROI average used when comparing doughnut
% positioning strategies
allxy_groundtruth = linspace(-Lpar/2,Lpar/2,Nxy);
[XX,YY] = meshgrid(allxy_groundtruth,allxy_groundtruth);
Lparmask = double(sqrt(XX.^2+YY.^2)<=1.0*(1+1/Nxy)*Lpar/2);

% create figure
numcases = numel(allsimulation_cases);
ffig = figure('Position',[64 32 580 (7/5)*920]);
tiledlayout(numcases,4,'TileSpacing','tight','Padding','tight'); % 4 grid columns per row: 1 narrow tile for the orientation label, 3 (spanned) for the bar chart

% loop over cases
for jcase = 1:numcases
    base_simulation_case = allsimulation_cases{jcase};

    % ============================================================
    % compare doughnut positioning strategies
    % ============================================================
    sigma_xy_compare = zeros(1,Ndough);
    bias_xy_compare = zeros(1,Ndough);
    delta_bias_xy_compare = zeros(1,Ndough);

    for jdough = 1:Ndough

        simulation_case_compare = strcat(base_simulation_case,doughnut_positionings{jdough});
        casename_compare = strcat('fitdata/',num2str(simulation_case_compare));

        % initialize arrays for this doughnut positioning
        xall_mean_cmp = zeros(Nxy,Nxy);
        xall_std_cmp = zeros(Nxy,Nxy);
        yall_mean_cmp = zeros(Nxy,Nxy);
        yall_std_cmp = zeros(Nxy,Nxy);

        for iix = 1:Nxy
            for iiy = 1:Nxy

                loadfilename = strcat(mydatadir,casename_compare,'_iix',num2str(iix),'_iiy', num2str(iiy),'.mat');
                S = load(loadfilename,...
                    'thetameanmeanall','thetastdmeanall');

                xall_mean_cmp(iix,iiy) = S.thetameanmeanall(1);
                xall_std_cmp(iix,iiy)  = S.thetastdmeanall(1);
                yall_mean_cmp(iix,iiy) = S.thetameanmeanall(2);
                yall_std_cmp(iix,iiy)  = S.thetastdmeanall(2);
            end
        end

        % sigma_xy over ROI
        locunc_xy_cmp = sqrt((xall_std_cmp.^2 + yall_std_cmp.^2)/2);

        % B_xy over ROI
        bias_xy_cmp = sqrt(xall_mean_cmp.^2 + yall_mean_cmp.^2);

        % Delta B_xy over ROI
        xmean_masked = xall_mean_cmp;
        ymean_masked = yall_mean_cmp;
        xmean_masked(~Lparmask) = 0;
        ymean_masked(~Lparmask) = 0;

        bx_mean = sum(xmean_masked,'all') / sum(Lparmask,'all');
        by_mean = sum(ymean_masked,'all') / sum(Lparmask,'all');

        bx2_mean = sum(xmean_masked.^2,'all') / sum(Lparmask,'all');
        by2_mean = sum(ymean_masked.^2,'all') / sum(Lparmask,'all');

        bx_std = sqrt(max(0,bx2_mean - bx_mean.^2));
        by_std = sqrt(max(0,by2_mean - by_mean.^2));

        delta_b_xy_cmp = sqrt(bx_std.^2 + by_std.^2);

        % apply ROI mask before averaging sigma and B
        locunc_xy_cmp(~Lparmask) = 0;
        bias_xy_cmp(~Lparmask) = 0;

        sigma_xy_compare(jdough) = sum(locunc_xy_cmp,'all') / sum(Lparmask,'all');
        bias_xy_compare(jdough) = sum(bias_xy_cmp,'all') / sum(Lparmask,'all');
        delta_bias_xy_compare(jdough) = delta_b_xy_cmp;

    end

    % ------------------------------------------------------------
    % narrow tile: orientation label only, no axes/box, sits to the
    % left of the bar chart
    % ------------------------------------------------------------
    nexttile
    axis off
    xlim([0 1])
    ylim([0 1])
    if jcase ~= numcases
        t1 = text(0.5,0.62,allpollabels{jcase},'Units','normalized','HorizontalAlignment','center');
        t1.FontSize = 14;
        t1.FontWeight = 'bold';
        t2 = text(0.5,0.38,allazilabels{jcase},'Units','normalized','HorizontalAlignment','center');
        t2.FontSize = 12;
        t2.FontWeight = 'bold';
    else
        t1 = text(0.5,0.5,allpollabels{jcase},'Units','normalized','HorizontalAlignment','center');
        t1.FontSize = 14;
        t1.FontWeight = 'bold';
    end

    % ------------------------------------------------------------
    % wide tile (spans 3 grid columns): bar chart comparing doughnut
    % positioning strategies
    % ------------------------------------------------------------
    nexttile([1 3])
    box on
    hold on

    compare_data = [sigma_xy_compare(:), bias_xy_compare(:), delta_bias_xy_compare(:)];
    bh = bar(compare_data,'grouped');

    if jcase == 1
        hleg = legend({'$\bar{\sigma}_{xy}$','$\bar{B}_{xy}$','${\Delta}B_{xy}$'},'Interpreter','latex');
        hleg.Location = 'northoutside';
        hleg.Orientation = 'horizontal';
        hleg.FontSize = 12;
    end

    set(gca,'XTick',1:Ndough)
    if jcase == numcases
        xticklabels(doughnut_labels)
        xtickangle(25)
        % xlabel('doughnut positioning')
    else
        xticklabels({})
    end

    ylabel('(nm)')
    aaxis = gca;
    aaxis.FontSize = 12;

    ymax_here = max(compare_data(:));
    ylim([0 1.15*ymax_here + eps])

    ttext = text(-0.07,1.,panellabels{jcase}, ...
    'Units','normalized', ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom');
    ttext.FontSize = 12;
    ttext.HorizontalAlignment = 'center';

end

% saveas(ffig,'figure6.png')
% saveas(ffig,'figure6.svg')