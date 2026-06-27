% Bias and standard deviation of photon-count and background estimates
% (N_ph, b) for seven vectorial fixed-dipole simulation cases.
%
% Layout: 7 rows (orientations) x 4 columns
%   Col 1: signed bias of N_ph  [phot]   = thetameanmeanall(5) - 500
%   Col 2: std  of N_ph         [phot]
%   Col 3: signed bias of b     [phot]   = thetameanmeanall(6) - 5
%   Col 4: std  of b            [phot]
%
% N_ph and b are stored as raw estimates (not ground-truth-subtracted),
% so the true values are subtracted here to obtain the bias.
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

% True values to subtract from the raw stored estimates
true_Nph = 500;
true_bg  = 5;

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
bias_Nph_all  = cell(numcases, 1);
sigma_Nph_all = cell(numcases, 1);
bias_bg_all   = cell(numcases, 1);
sigma_bg_all  = cell(numcases, 1);

max_abs_bias_Nph = 0;   max_abs_bias_bg = 0;
min_sig_Nph = Inf;      max_sig_Nph = 0;
min_sig_bg  = Inf;      max_sig_bg  = 0;

for jcase = 1:numcases

    sim_case = strcat(allsimulation_cases{jcase}, run_suffix);
    casename = strcat('fitdata/', sim_case);

    bN = NaN(Nxy, Nxy);   sN = NaN(Nxy, Nxy);
    bb = NaN(Nxy, Nxy);   sb = NaN(Nxy, Nxy);

    for iix = 1:Nxy
        for iiy = 1:Nxy
            fname = strcat(mydatadir, casename, ...
                '_iix', num2str(iix), '_iiy', num2str(iiy), '.mat');
            load(fname, 'thetameanmeanall', 'thetastdmeanall');

            % N_ph and b are stored as raw estimates; subtract true values
            bN(iix,iiy) = thetameanmeanall(5) - true_Nph;
            sN(iix,iiy) = thetastdmeanall(5);
            bb(iix,iiy) = thetameanmeanall(6) - true_bg;
            sb(iix,iiy) = thetastdmeanall(6);
        end
    end

    % Transpose: stored as (x-index, y-index), display as (y-index, x-index)
    bN = bN.';  sN = sN.';  bb = bb.';  sb = sb.';

    % Mask outside probing circle
    bN(~Lparmask) = NaN;  sN(~Lparmask) = NaN;
    bb(~Lparmask) = NaN;  sb(~Lparmask) = NaN;

    bias_Nph_all{jcase}  = bN;
    sigma_Nph_all{jcase} = sN;
    bias_bg_all{jcase}   = bb;
    sigma_bg_all{jcase}  = sb;

    % Update colour-limit accumulators
    masked_vals = @(m) m(Lparmask==1 & ~isnan(m));
    max_abs_bias_Nph = max(max_abs_bias_Nph, max(abs(masked_vals(bN))));
    max_abs_bias_bg  = max(max_abs_bias_bg,  max(abs(masked_vals(bb))));
    min_sig_Nph = min(min_sig_Nph, min(masked_vals(sN)));
    max_sig_Nph = max(max_sig_Nph, max(masked_vals(sN)));
    min_sig_bg  = min(min_sig_bg,  min(masked_vals(sb)));
    max_sig_bg  = max(max_sig_bg,  max(masked_vals(sb)));

end

% Symmetric bias limits; round to one decimal for clean colorbar ticks
clims_bias_Nph = [-1  1] * ceil(max_abs_bias_Nph * 10) / 10;
clims_bias_bg  = [-1  1] * ceil(max_abs_bias_bg  * 10) / 10;
clims_sig_Nph  = [floor(min_sig_Nph*10)/10,  ceil(max_sig_Nph*10)/10];
clims_sig_bg   = [floor(min_sig_bg *10)/10,  ceil(max_sig_bg *10)/10];

col_clims  = { clims_bias_Nph, clims_sig_Nph, clims_bias_bg, clims_sig_bg };
col_titles = { 'bias N_{ph} [phot]', '{\sigma}_{N} [phot]', ...
               'bias b [phot]',      '{\sigma}_{b} [phot]'  };

%% ── Figure ───────────────────────────────────────────────────────────────
ffig = figure('Position', [40 40 1600 1700]);
tiledlayout(numcases, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

allphi = linspace(0, 2*pi, 150);

for jcase = 1:numcases

    maps = { bias_Nph_all{jcase},  sigma_Nph_all{jcase}, ...
             bias_bg_all{jcase},   sigma_bg_all{jcase}   };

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

        % Row orientation label (left column only)
        if jcol == 1
            trow = text(-1.20*Lpar/2, 0, ...
                sprintf('%s\n%s', allpollabels{jcase}, allazilabels{jcase}));
            trow.FontSize            = 12;
            trow.HorizontalAlignment = 'right';
            trow.VerticalAlignment   = 'middle';
            trow.FontWeight          = 'bold';
            trow.Clipping            = 'off';
        end

    end
end

% saveas(ffig, 'figure_Nph_bg_bias_sigma.png')
% saveas(ffig, 'figure_Nph_bg_bias_sigma.svg')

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