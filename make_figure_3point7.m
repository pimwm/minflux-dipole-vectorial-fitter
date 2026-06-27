
% Part 1: noiseless f(L,alpha) and Delta(alpha) = f(L1,alpha)-f(L2,alpha)
%         at the search-circle center (x0=y0=0).
% Part 2: Monte Carlo simulation of the actual photon-counting + per-ring
%         phasor + quartic inversion pipeline, sweeping true alpha.
%

clear; clc; close all;

clear; clc; close all;

%% Parameters
lambda = 520;
NA     = 1.45;
n_med  = 1.52;

L1 = 100;
L2 = 50;

Nph = 500;
b_bg = 5;
S    = 200;

theta_outer = [0, 2*pi/3, 4*pi/3];
theta_inner = [pi/3, pi, 5*pi/3];

beta_true_deg = 0;

%% Q-functions
u1 = NA/lambda * (L1/2);
u2 = NA/lambda * (L2/2);

Q0_1 = Q0_integral(u1, NA, n_med);
Q1_1 = Q1_integral(u1, NA, n_med);
Q2_1 = Q2_integral(u1, NA, n_med);

Q0_2 = Q0_integral(u2, NA, n_med);
Q1_2 = Q1_integral(u2, NA, n_med);
Q2_2 = Q2_integral(u2, NA, n_med);

A1 = Q0_1^2;
B1 = 2*Q1_1^2;
C1 = (L1/2)*sqrt(2)*Q1_1*Q0_1;

A2 = Q0_2^2;
B2 = 2*Q1_2^2;
C2 = (L2/2)*sqrt(2)*Q1_2*Q0_2;

%% Alpha sweep
alpha_true_grid = [1 5 8 10 15 20 30 45 60 75 85 89];
n_grid = numel(alpha_true_grid);

small_med = nan(1,n_grid);
small_lo  = nan(1,n_grid);
small_hi  = nan(1,n_grid);

large_med = nan(1,n_grid);
large_lo  = nan(1,n_grid);
large_hi  = nan(1,n_grid);

rng(12345);

for ia = 1:n_grid

    alpha_r = deg2rad(alpha_true_grid(ia));
    beta_r  = deg2rad(beta_true_deg);

    H_out = H_fixed_dipole(alpha_r,beta_r,theta_outer,Q0_1,Q1_1,Q2_1);
    H_in  = H_fixed_dipole(alpha_r,beta_r,theta_inner,Q0_2,Q1_2,Q2_2);

    eta = sum(H_out) + sum(H_in);

    mu_out = Nph*H_out/eta + b_bg;
    mu_in  = Nph*H_in/eta  + b_bg;
    mu_0   = b_bg;

    n0    = my_poissrnd(repmat(mu_0,S,1));
    n_out = my_poissrnd(repmat(mu_out,S,1));
    n_in  = my_poissrnd(repmat(mu_in,S,1));

    [x1,y1] = phasor_estimate(n_out,theta_outer,L1/2,n0);
    [x2,y2] = phasor_estimate(n_in ,theta_inner,L2/2,n0);

    Dmag = hypot(x1-x2,y1-y2);

    small_roots = nan(S,1);
    large_roots = nan(S,1);

    for s = 1:S

        D = Dmag(s);

        coeffs = [ ...
            D*A1*A2,...
            (A1*C2-A2*C1),...
            D*(A1*B2+A2*B1),...
            (B1*C2-B2*C1),...
            D*B1*B2];

        r = roots(coeffs);

        tol = 1e-6 * max(1,max(abs(real(r))));
        mask = abs(imag(r)) < tol & real(r) > 0;

        realpos = real(r(mask));

        if isempty(realpos)
            continue
        end

        small_roots(s) = atand(min(realpos));
        large_roots(s) = atand(max(realpos));

    end

    small_med(ia) = median(small_roots,'omitnan');
    small_lo(ia)  = my_prctile(small_roots,25);
    small_hi(ia)  = my_prctile(small_roots,75);

    large_med(ia) = median(large_roots,'omitnan');
    large_lo(ia)  = my_prctile(large_roots,25);
    large_hi(ia)  = my_prctile(large_roots,75);

end

%% Plot only the Monte Carlo result

figure;
hold on;

plot([0 90],[0 90],':','Color',[0.5 0.5 0.5],'LineWidth',1.5);

errorbar(alpha_true_grid,...
         large_med,...
         large_med-large_lo,...
         large_hi-large_med,...
         '-o',...
         'LineWidth',1.5);

errorbar(alpha_true_grid,...
         small_med,...
         small_med-small_lo,...
         small_hi-small_med,...
         '-s',...
         'LineWidth',1.5);

xlabel('true polar angle \alpha_{true} (deg)');
ylabel('recovered \alpha_0 (deg)');

legend('\alpha_0=\alpha_{true}',...
       'large root',...
       'small root',...
       'Location','northwest');

title(sprintf('Monte Carlo (N=%d, b=%d, S=%d)',Nph,b_bg,S));

xlim([0 90]);
ylim([0 90]);
grid on;
box on;


%% ============================ Helper functions ============================

function val = Q0_integral(u, NA, n_med)
    val = pi * integral(@(v) v.*(1+cos(theta_of_v(v,NA,n_med))) ...
                  ./sqrt(cos(theta_of_v(v,NA,n_med))) .* besselj(1, 2*pi*u*v), 0, 1);
end

function val = Q1_integral(u, NA, n_med)
    val = sqrt(2)*pi * integral(@(v) v.*sin(theta_of_v(v,NA,n_med)) ...
                  ./sqrt(cos(theta_of_v(v,NA,n_med))) .* besselj(2, 2*pi*u*v), 0, 1);
end

function val = Q2_integral(u, NA, n_med)
    val = pi * integral(@(v) v.*(1-cos(theta_of_v(v,NA,n_med))) ...
                  ./sqrt(cos(theta_of_v(v,NA,n_med))) .* besselj(3, 2*pi*u*v), 0, 1);
end

function th = theta_of_v(v, NA, n_med)
    s = v*NA/n_med;
    s = min(max(s,-1),1);
    th = asin(s);
end

function H = H_fixed_dipole(alpha_r, beta_r, theta_k, Q0v, Q1v, Q2v)
    % Fixed-dipole absorption PSF (Stallinga/Wang/Rieger eq. 67), evaluated
    % at r0=0 so that psi_k = theta_k + pi exactly for every spot in the ring.
    sa = sin(alpha_r); ca = cos(alpha_r);
    Aterm = 0.5*((Q0v^2+Q2v^2)*sa^2 + 2*Q1v^2*ca^2);
    Bterm = Q0v*Q2v*sa^2;
    Cterm = sqrt(2)*Q1v*(Q0v-Q2v)*sa*ca;
    H = Aterm + Bterm*cos(2*theta_k - 2*beta_r) - Cterm*sin(theta_k - beta_r);
end

function [x0, y0] = phasor_estimate(n_ring, theta_ring, rho, n0)
    % n_ring: Sx3 photon counts for the 3 spots of one ring (rows = reps)
    % theta_ring: 1x3 spot angles: n0: Sx1 center-spot counts
    Sc = n_ring * cos(theta_ring)';
    Ss = n_ring * sin(theta_ring)';
    denom = sum(n_ring,2) - 3*n0;
    x0 = -rho * Sc ./ denom;
    y0 = -rho * Ss ./ denom;
end

function k = my_poissrnd(mu)
    % Dependency-free Poisson sampler (Knuth's algorithm), elementwise over
    % mu. Avoids requiring the Statistics and Machine Learning Toolbox.
    sz = size(mu);
    mu = mu(:);
    L = exp(-mu);
    k = zeros(size(mu));
    p = ones(size(mu));
    done = false(size(mu));
    while ~all(done)
        idx = ~done;
        k(idx) = k(idx) + 1;
        p(idx) = p(idx) .* rand(sum(idx),1);
        done(idx) = p(idx) <= L(idx);
    end
    k = reshape(k - 1, sz);
end

function p = my_prctile(x, p_val)
    % Dependency-free percentile (linear interpolation), ignores NaNs.
    % Avoids requiring the Statistics and Machine Learning Toolbox.
    x = sort(x(~isnan(x)));
    n = length(x);
    if n == 0
        p = NaN; return;
    end
    idx = (p_val/100)*(n-1) + 1;
    lo = floor(idx); hi = ceil(idx);
    if lo == hi
        p = x(lo);
    else
        p = x(lo) + (idx-lo)*(x(hi)-x(lo));
    end
end