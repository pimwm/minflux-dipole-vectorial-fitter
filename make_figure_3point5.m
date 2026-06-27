% Scatter of individual per-repetition position estimates at three grid
% points, for three different vectorial fixed-dipole simulation cases,
% shown as a 3x3 grid of subplots (rows = case, columns = grid point).
% Only converged (non-outlier) fits are shown. Points are colour-coded
% by the predicted pola (alpha, theta 3). All subplots share a single
% colour scale and a single shared colour bar; no per-subplot legend.
% Ground truth position is marked with a black star in each panel.
%
% Edit the settings block below, then run from the directory containing
% your 'fitdata/' folder.
%
% copyright Sjoerd Stallinga, TU Delft, 2025

clear all
close all

% ============================================================
% settings -- edit these
% ============================================================
cases = { 'vectorial_fixed_lateral_azim0', ...
          'vectorial_fixed_tilted_azim0', ...
          'vectorial_fixed_axial' };
case_labels = { 'lateral, azim=0', 'tilted, azim=0', 'axial' };

% Row orientation labels: match the bold style from the bias/variance figure.
% pol_labels uses TeX Greek letters; azi_labels is empty for axial (no azimuth).
% Adjust x_label_offset below if the text overlaps ticks or the figure edge.
pol_labels = { '{\alpha}={\pi}/2', '{\alpha}={\pi}/4', '{\alpha}=0' };
azi_labels = { '{\beta}=0',        '{\beta}=0',        ''           };
x_label_offset = -0.40;   % normalised axes units (negative = left of axes)

run_suffix = '_vec_doublecircle_Nxy21_Nph500_Nreps200_initvalue_x0y0approx';

gridpoints = { [15,11], [11,11], [11,15] };

Nxy = 21;
mydatadir = strcat(pwd,'/');

clim_common = [0 90];

halfrange_nm = [];
auto_zoom_percentile = 95;
auto_zoom_margin = 1.15;
% ============================================================

Ncases = numel(cases);
Ngrid  = numel(gridpoints);

% ----- load everything first so a common colour scale can be fixed -----
x_reps    = cell(Ncases,Ngrid);
y_reps    = cell(Ncases,Ngrid);
pola_reps = cell(Ncases,Ngrid);
ok_mask   = cell(Ncases,Ngrid);
x_true    = zeros(Ncases,Ngrid);
y_true    = zeros(Ncases,Ngrid);

allpola_ok = [];
radial_dev = [];

for jc = 1:Ncases
  for jg = 1:Ngrid
    iix = gridpoints{jg}(1);
    iiy = gridpoints{jg}(2);

    simulation_case = strcat(cases{jc},run_suffix);
    casename = strcat('fitdata/',num2str(simulation_case));
    loadfilename = strcat(mydatadir,casename,'_iix',num2str(iix),'_iiy',num2str(iiy),'.mat');

    S = load(loadfilename,'parameters','thetastoreall','outliersall');

    theta_raw = squeeze(S.thetastoreall(:,:,end));
    if size(theta_raw,2) <= 8 && size(theta_raw,1) > size(theta_raw,2)
        theta_raw = theta_raw';
    end
    x_reps{jc,jg}    = theta_raw(1,:);
    y_reps{jc,jg}    = theta_raw(2,:);
    pola_reps{jc,jg} = theta_raw(3,:) * (180/pi);

    outliers_raw = S.outliersall;
    if isvector(outliers_raw) && numel(outliers_raw)==numel(x_reps{jc,jg})
        ok_mask{jc,jg} = ~logical(outliers_raw(:)');
    else
        ok_mask{jc,jg} = true(size(x_reps{jc,jg}));
    end

    Lpar = S.parameters.Lpar;
    allxy_groundtruth = linspace(-Lpar/2,Lpar/2,Nxy);
    x_true(jc,jg) = allxy_groundtruth(iix);
    y_true(jc,jg) = allxy_groundtruth(iiy);

    ok = ok_mask{jc,jg};
    allpola_ok = [allpola_ok, pola_reps{jc,jg}(ok)]; %#ok<AGROW>
    dx = x_reps{jc,jg}(ok) - x_true(jc,jg);
    dy = y_reps{jc,jg}(ok) - y_true(jc,jg);
    radial_dev = [radial_dev, hypot(dx,dy)]; %#ok<AGROW>
  end
end

n_out = sum(allpola_ok < clim_common(1) | allpola_ok > clim_common(2));
if n_out > 0
    fprintf(['Note: %d of %d converged fits have alpha outside [%g,%g] deg ', ...
        '(data range [%.1f, %.1f]). These points are shown saturated at ', ...
        'the colour-bar edge -- you may want to check why they fall ', ...
        'outside the physical range.\n'], ...
        n_out, numel(allpola_ok), clim_common(1), clim_common(2), ...
        min(allpola_ok), max(allpola_ok));
end

if isempty(halfrange_nm)
    sorted_dev = sort(radial_dev);
    idx = ceil(auto_zoom_percentile/100 * numel(sorted_dev));
    idx = min(max(idx,1), numel(sorted_dev));
    halfrange_nm = auto_zoom_margin * sorted_dev(idx);
    fprintf('Auto zoom: half-range set to %.1f nm (%gth percentile of radial deviation x %.2f margin)\n', ...
        halfrange_nm, auto_zoom_percentile, auto_zoom_margin);
end

% ============================================================
% plotting: 3x3 grid, rows = case, columns = grid point
% ============================================================
fig = figure('Position',[50 50 1300 1150]);
colormap(fig,'parula')

t = tiledlayout(fig,Ncases,Ngrid,'TileSpacing','tight','Padding','tight');
set(groot, 'defaultAxesFontSize', 13)


for jc = 1:Ncases
  for jg = 1:Ngrid
    nexttile(t)
    ok = ok_mask{jc,jg};

    scatter(x_reps{jc,jg}(ok), y_reps{jc,jg}(ok), 18, ...
        pola_reps{jc,jg}(ok), 'filled', 'MarkerFaceAlpha', 0.6)
    hold on
    plot(x_true(jc,jg), y_true(jc,jg), 'k*', 'MarkerSize', 11, 'LineWidth', 1.5)
    hold off

    caxis(clim_common)
    axis equal
    box on

    if ~isempty(halfrange_nm)
        xlim(x_true(jc,jg) + [-halfrange_nm, halfrange_nm])
        ylim(y_true(jc,jg) + [-halfrange_nm, halfrange_nm])
    end

    if jc == 1
        title(sprintf('(%.0f, %.0f) nm', x_true(jc,jg), y_true(jc,jg)))
    end

    if jg == 1
        ylabel('y (nm)')

        % ── Bold orientation label left of the row (bias/variance style) ──
        % Uses normalised axes coordinates so the position is independent
        % of the data range.  Adjust x_label_offset at the top if needed.
        text(x_label_offset, 0.62, pol_labels{jc}, ...
            'Units',               'normalized', ...
            'HorizontalAlignment', 'center', ...
            'FontSize',            16, ...
            'FontWeight',          'bold', ...
            'Interpreter',         'tex', ...
            'Clipping',            'off')

        if ~isempty(azi_labels{jc})
            text(x_label_offset, 0.48, azi_labels{jc}, ...
                'Units',               'normalized', ...
                'HorizontalAlignment', 'center', ...
                'FontSize',            16, ...
                'FontWeight',          'bold', ...
                'Interpreter',         'tex', ...
                'Clipping',            'off')
        end
    end

    if jc == Ncases
        xlabel('x (nm)')
    end
  end
end

cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = '\alpha (deg)';
cb.FontSize = 16;

% title(t, 'Vectorial fits per case and grid point (black star = ground truth)')