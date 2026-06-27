% Plot MINFLUX probing geometry: doughnut positions and two probing circles
% copyright Pim Meekel, TU Delft, 2026

clear all
close all

parameters = set_parameters_minfluxfitter;

L1 = parameters.Lpar;
L2 = L1 / 2;

phi = linspace(0, 2*pi, 360);

figure('Position', [200 200 480 520]);
hold on; axis equal; axis off;

plot(L1/2 * cos(phi), L1/2 * sin(phi), 'k--', 'LineWidth', 1.4);
plot(L2/2 * cos(phi), L2/2 * sin(phi), 'k:', 'LineWidth', 1.4);

plot(parameters.Ydoughnut, parameters.Xdoughnut, 'r*', 'MarkerSize', 10);

xlim([-L1/2-15,  L1/2+15]);
ylim([-L1/2-38,  L1/2+15]);

drawnow
ax = gca;
ap = ax.Position;
xl = xlim; yl = ylim;
d2n = @(x,y) [ap(1)+(x-xl(1))/(xl(2)-xl(1))*ap(3), ...
               ap(2)+(y-yl(1))/(yl(2)-yl(1))*ap(4)];

% L1 double arrow
ya1 = -(L1/2 + 12);
p1 = d2n(-L1/2, ya1);  p2 = d2n(L1/2, ya1);
annotation('doublearrow', [p1(1) p2(1)], [p1(2) p2(2)], 'LineWidth', 1.2);
text(0, ya1+6, sprintf('L_1 = %g nm', L1), ...
     'HorizontalAlignment', 'center', 'FontSize', 10);

% L2 double arrow
ya2 = -(L1/2 + 26);
p3 = d2n(-L2/2, ya2);  p4 = d2n(L2/2, ya2);
annotation('doublearrow', [p3(1) p4(1)], [p3(2) p4(2)], 'LineWidth', 1.2);
text(0, ya2+6, sprintf('L_2 = %g nm', L2), ...
     'HorizontalAlignment', 'center', 'FontSize', 10);

% title('MINFLUX probing geometry', 'FontSize', 12);