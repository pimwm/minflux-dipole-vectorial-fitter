% Bias and standard deviation of orientation estimates (alpha, beta)
% for seven vectorial fixed-dipole simulation cases.
%
% Layout: 7 rows (orientations) x 4 columns
%   Col 1: signed bias of alpha  [deg]
%   Col 2: std  of alpha         [deg]
%   Col 3: signed bias of beta   [deg]
%   Col 4: std  of beta          [deg]
%
% Colour scales are shared per column across all rows.
% Bias columns use a symmetric scale centred at zero.
%
% copyright Pim Meekel, TU Delft, 2026

clear all; close all;

%% ── Simulation cases ─────────────────────────────────────────────────────
allsimulation_cases = { ...
    'vectorial_fixed_lateral_azim0',  'vectorial_fixed_lateral_azim45',  'vectorial_fixed_lateral_azim90', ...
    'vectorial_fixed_tilted_azim0',   'vectorial_fixed_tilted_azim45',   'vectorial_fixed_tilted_azim90', ...
    'vectorial_fixed_axial' };

allpollabels = { '{\alpha}={\pi}/2','{\alpha}={\pi}/2','{\alpha}={\pi}/2', ...
                 '{\alpha}={\pi}/4','{\alpha}={\pi}/4','{\alpha}={\pi}/4', ...
                 '{\alpha}=0' };
allazilabels = { '{\beta}=0','{\beta}={\pi}/4','{\beta}={\pi}/2', ...
                 '{\beta}=0','{\beta}={\pi}/4','{\beta}={\pi}/2', ...
                 '' };

run_suffix = '_vec_doublecircle_Nxy21_Nph500_initvalue_x0y0approx';
mydatadir  = strcat(pwd, '/');

%% ── Grid and mask ────────────────────────────────────────────────────────
Nxy        = 21;
parameters = set_parameters_minfluxfitter;
Lpar       = parameters.Lpar;
allxy      = linspace(-Lpar/2, Lpar/2, Nxy);
[XX,YY]    = meshgrid(allxy, allxy);
Lparmask   = double(sqrt(XX.^2 + YY.^2) <= (1 + 1/Nxy) * Lpar/2);

numcases       = numel(allsimulation_cases);
allpanellabels = make_panel_labels(numcases, 4);

%% ── Load data ────────────────────────────────────────────────────────────
bias_pola_all  = cell(numcases, 1);
sigma_pola_all = cell(numcases, 1);
bias_azim_all  = cell(numcases, 1);
sigma_azim_all = cell(numcases, 1);

% Accumulators for shared colour limits
max_abs_bias_pola = 0;   max_abs_bias_azim = 0;
min_sig_pola = Inf;      max_sig_pola = 0;
min_sig_azim = Inf;      max_sig_azim = 0;

for jcase = 1:numcases

    sim_case = strcat(allsimulation_cases{jcase}, run_suffix);
    casename = strcat('fitdata/', sim_case);

    bp = NaN(Nxy, Nxy);   sp = NaN(Nxy, Nxy);
    ba = NaN(Nxy, Nxy);   sa = NaN(Nxy, Nxy);

    for iix = 1:Nxy
        for iiy = 1:Nxy
            fname = strcat(mydatadir, casename, ...
                '_iix', num2str(iix), '_iiy', num2str(iiy), '.mat');
            load(fname, 'thetameanmeanall', 'thetastdmeanall');

            % thetameanmeanall(3/4) = mean estimate minus true value (rad)
            % thetastdmeanall(3/4)  = std of estimate (rad)
            bp(iix,iiy) = rad2deg(thetameanmeanall(3));
            sp(iix,iiy) = rad2deg(thetastdmeanall(3));
            ba(iix,iiy) = rad2deg(thetameanmeanall(4));
            sa(iix,iiy) = rad2deg(thetastdmeanall(4));
        end
    end

    % Transpose: stored as (x-index, y-index), display as (y-index, x-index)
    bp = bp.';  sp = sp.';  ba = ba.';  sa = sa.';

    % Mask outside probing circle
    bp(~Lparmask) = NaN;  sp(~Lparmask) = NaN;
    ba(~Lparmask) = NaN;  sa(~Lparmask) = NaN;

    bias_pola_all{jcase}  = bp;
    sigma_pola_all{jcase} = sp;
    bias_azim_all{jcase}  = ba;
    sigma_azim_all{jcase} = sa;

    % Update colour-limit accumulators (ignore NaN outside mask)
    masked_vals = @(m) m(Lparmask==1 & ~isnan(m));
    max_abs_bias_pola = max(max_abs_bias_pola, max(abs(masked_vals(bp))));
    max_abs_bias_azim = max(max_abs_bias_azim, max(abs(masked_vals(ba))));
    min_sig_pola = min(min_sig_pola, min(masked_vals(sp)));
    max_sig_pola = max(max_sig_pola, max(masked_vals(sp)));
    min_sig_azim = min(min_sig_azim, min(masked_vals(sa)));
    max_sig_azim = max(max_sig_azim, max(masked_vals(sa)));

end

% Symmetric bias limits; round to one decimal for clean colorbar ticks
clims_bias_pola = [-1  1] * ceil(max_abs_bias_pola * 10) / 10;
clims_bias_azim = [-1  1] * ceil(max_abs_bias_azim * 10) / 10;
clims_sig_pola  = [floor(min_sig_pola*10)/10,  ceil(max_sig_pola*10)/10];
clims_sig_azim  = [floor(min_sig_azim*10)/10,  ceil(max_sig_azim*10)/10];

col_clims  = { clims_bias_pola, clims_sig_pola, clims_bias_azim, clims_sig_azim };
col_titles = { 'bias {\alpha} [deg]', '{\sigma}_{\alpha} [deg]', ...
               'bias {\beta} [deg]',  '{\sigma}_{\beta} [deg]'  };

%% ── Figure ───────────────────────────────────────────────────────────────
ffig = figure('Position', [40 40 1600 1700]);
tiledlayout(numcases, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

allphi = linspace(0, 2*pi, 150);

for jcase = 1:numcases

    maps = { bias_pola_all{jcase},  sigma_pola_all{jcase}, ...
             bias_azim_all{jcase},  sigma_azim_all{jcase} };

    for jcol = 1:4

        nexttile; hold on;

        imagesc(allxy, allxy, maps{jcol});
        set(gca, 'YDir', 'normal');
        clim(col_clims{jcol});
        plot(Lpar/2 * cos(allphi), Lpar/2 * sin(allphi), 'k--');
        xlim([-Lpar/2, Lpar/2]); ylim([-Lpar/2, Lpar/2]);
        alpha(double(~isnan(maps{jcol})));
        axis image; axis off;

        hc = colorbar;
        hc.FontSize = 8;

        % Column title on first row only
        if jcase == 1
            ttit = title(col_titles{jcol});
            ttit.FontSize = 12;
        end

        % Panel label (upper-left corner)
        ttext = text(-0.95*Lpar/2, 0.95*Lpar/2, allpanellabels{jcase,jcol});
        ttext.FontSize            = 11;
        ttext.HorizontalAlignment = 'center';
        ttext.FontWeight          = 'bold';

        % Row orientation label (left column only, same bold style as other figures)
        if jcol == 1
            trow = text(-1.20*Lpar/2, 0, ...
                sprintf('%s\n%s', allpollabels{jcase}, allazilabels{jcase}));
            trow.FontSize             = 12;
            trow.HorizontalAlignment  = 'right';
            trow.VerticalAlignment    = 'middle';
            trow.FontWeight           = 'bold';
            trow.Clipping             = 'off';
        end

    end
end

% saveas(ffig, 'figure_orientation_bias_sigma.png')
% saveas(ffig, 'figure_orientation_bias_sigma.svg')

%% ── Local functions ──────────────────────────────────────────────────────
function labels = make_panel_labels(nrows, ncols)
    labels  = cell(nrows, ncols);
    letters = 'abcdefghijklmnopqrstuvwxyz';
    for irow = 1:nrows
        for icol = 1:ncols
            labels{irow,icol} = sprintf('%c_{%d}', letters(irow), icol);
        end
    end
end