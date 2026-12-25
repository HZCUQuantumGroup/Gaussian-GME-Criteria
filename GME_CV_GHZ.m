%% ========================================================================
%  GME Certification for Noisy CV-GHZ States
%  ------------------------------------------------------------------------
%  Description:
%    Computes the analytical GME certification boundary (minimum squeezing
%    tanh(r) vs. channel loss 1 - eta) for noisy multimode CV-GHZ states up
%    to n = 10^8 modes, and plots the tolerable loss scaling across system
%    sizes at fixed thermal noise.
%
%  Requirements:
%    Standard MATLAB (no additional toolboxes required).
%
%  Output:
%    CVGHZ.eps (vector graphic of Panels a and b)
%% ========================================================================

clear; clc; close all;

%% 1. Figure Setup and Model Parameters
% Single-column Nature-style canvas (9.2 cm x 10.8 cm)
fig = figure('Units', 'centimeters', 'Position', [2, 2, 9.2, 10.8], 'Color', 'w');
set(fig, 'PaperPositionMode', 'auto');

% Colorblind-friendly palette (Okabe-Ito)
col_blue   = [0, 114, 178] / 255;
col_orange = [213, 94, 0]  / 255;
col_green  = [0, 158, 115] / 255;

% Scaling configurations: {n_modes, m_param, loss_scaling, grid_margin, k0_mode}
configs = {
    10^2, 6,  1.11, 0.000123, '1';
    10^3, 10, 3.0,  0.000123, 'n/2';
    10^4, 13, 5.0,  0.000123, '1';
    10^5, 13, 6.8,  0.000123, '1';
    10^6, 20, 8.5,  0.000123, 'n/2';
    10^7, 23, 11.2, 0.000123, '1';
    10^8, 26, 14.0, 0.002123, '1'
};

num_grid  = 8000;          % Number of loss grid points
r_targets = [0.01, 0.5];   % Target squeezing levels tanh(r) for Panel (b)
v_fixed   = 1e-4;          % Fixed thermal noise parameter for scaling analysis

num_pts  = size(configs, 1);
n_vals   = cell2mat(configs(:, 1)).';
max_loss = NaN(length(r_targets), num_pts);

%% 2. Compute Certification Boundaries and Loss Scaling
for idx = 1:num_pts
    [x_v4, y_v4] = compute_boundary( ...
        configs{idx, 1}, configs{idx, 2}, configs{idx, 3}, ...
        configs{idx, 4}, configs{idx, 5}, v_fixed, num_grid);

    % Store the n = 10^8, v = 10^-4 curve for Panel (a)
    if configs{idx, 1} == 1e8
        x_1e8_v4 = x_v4;
        y_1e8_v4 = y_v4;
    end

    % Extract maximum tolerable channel loss for each target tanh(r)
    for r_i = 1:length(r_targets)
        valid_idx = find(y_v4 <= r_targets(r_i));
        if ~isempty(valid_idx)
            max_loss(r_i, idx) = max(x_v4(valid_idx));
        end
    end
end

% Compute the n = 10^8, v = 10^-8 boundary for Panel (a)
[x_1e8_v8, y_1e8_v8] = compute_boundary( ...
    1e8, 26, 14.0, 0.002123, '1', 1e-8, num_grid);

%% 3. Panel (a): Certification Boundary for n = 10^8 Modes
ax1 = subplot(2, 1, 1); hold on; box on;

scale_factor = 1e13;
x1_scaled = x_1e8_v8 * scale_factor;
x2_scaled = x_1e8_v4 * scale_factor;

% Shaded region indicating certified GME (for v = 10^-8)
x_fill = [x1_scaled, fliplr(x1_scaled)];
y_fill = [y_1e8_v8, ones(size(y_1e8_v8))];
p_fill = fill(x_fill, y_fill, col_blue, 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
    'DisplayName', 'Certified GME');

p1 = plot(x1_scaled, y_1e8_v8, '-',  'Color', col_blue,   'LineWidth', 1.6, ...
    'DisplayName', '$v = 10^{-8}$');
p2 = plot(x2_scaled, y_1e8_v4, '--', 'Color', col_orange, 'LineWidth', 1.6, ...
    'DisplayName', '$v = 10^{-4}$');

xlim([0, 1]);
ylim([0, 1.02]);
set(ax1, 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9, 'TickDir', 'in');
xlabel('Channel loss $(1-\eta) \times 10^{13}$', 'Interpreter', 'latex', 'FontSize', 9);
ylabel('$\tanh(r)$', 'Interpreter', 'latex', 'FontSize', 9);
title('100 million modes ($n = 10^8$)', 'Interpreter', 'latex', 'FontSize', 9);
text(-0.15, 1.08, 'a', 'Units', 'normalized', 'FontName', 'Arial', 'FontSize', 10);

legend([p_fill, p1, p2], 'Interpreter', 'latex', 'FontSize', 8.5, 'Location', 'southeast');
legend('boxoff');

%% 4. Panel (b): Tolerable Loss Scaling vs. Number of Modes
ax2 = subplot(2, 1, 2); hold on; box on;

loglog(n_vals, max_loss(1, :), '-^',  'Color', col_green,  'LineWidth', 1.2, ...
    'MarkerSize', 4, 'MarkerFaceColor', col_green,  'DisplayName', '$\tanh(r) = 0.01$');
loglog(n_vals, max_loss(2, :), '--s', 'Color', col_orange, 'LineWidth', 1.2, ...
    'MarkerSize', 4, 'MarkerFaceColor', col_orange, 'DisplayName', '$\tanh(r) = 0.5$');

set(ax2, 'XScale', 'log', 'YScale', 'log', ...
    'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9, 'TickDir', 'in');
xlim([50, 2e8]);
ylim([1e-15, 1e-1]);
xticks([10^2, 10^4, 10^6, 10^8]);
xticklabels({'10^2', '10^4', '10^6', '10^8'});

xlabel('Number of modes $n$', 'Interpreter', 'latex', 'FontSize', 9);
ylabel('Tolerable loss $(1-\eta)_{\max}$', 'Interpreter', 'latex', 'FontSize', 9);
title('Scaling at fixed noise ($v = 10^{-4}$)', 'Interpreter', 'latex', 'FontSize', 9);
text(-0.15, 1.1, 'b', 'Units', 'normalized', 'FontName', 'Arial', 'FontSize', 10);

legend('Interpreter', 'latex', 'FontSize', 8.5, 'Location', 'southwest');
legend('boxoff');

%% 5. Align Y-Labels and Export Vector Figure
drawnow;
yl1 = get(ax1, 'YLabel');
yl2 = get(ax2, 'YLabel');
set(yl1, 'Units', 'normalized');
set(yl2, 'Units', 'normalized');
pos1 = get(yl1, 'Position');
pos2 = get(yl2, 'Position');
set(yl1, 'Position', [pos2(1), pos1(2), pos1(3)]);

print(fig, 'CVGHZ.eps', '-depsc', '-painters');

%% ========================================================================
%  Local Functions
%% ========================================================================

function [x, y] = compute_boundary(n, m, scaling, del, k0_mode, v, num_grid)
% COMPUTE_BOUNDARY Evaluates the analytical GME threshold tanh(r) vs. loss.
%
% Inputs:
%   n        - Number of modes
%   m        - Sign-matrix subset parameter
%   scaling  - Dyadic scaling exponent controlling the loss sweep range
%   del      - Boundary margin for the loss grid
%   k0_mode  - Bipartition balance mode ('1' or 'n/2')
%   v        - Thermal noise parameter
%   num_grid - Number of grid points
%
% Outputs:
%   x        - Channel loss values (1 - eta)
%   y        - Minimum required squeezing threshold tanh(r)

    p  = 1;
    N2 = (1 + v) / (1 - v);

    if strcmp(k0_mode, 'n/2')
        k0 = fix(n / 2);
    else
        k0 = 1;
    end

    % Evaluate the bipartition weight parameter q
    if k0 < m
        q = 1 - 2 / n;
    elseif k0 == m
        q = 1 - 2 * (nchoosek(n - m - 1, k0 - 1) + nchoosek(n - m - 1, k0 - m)) ...
            / nchoosek(n, k0);
    elseif k0 == fix(n / 2)
        q = 1 - 2 * combinatorial_ratio(n, m);
    end

    x = zeros(1, num_grid - 1);
    y = zeros(1, num_grid - 1);
    z = zeros(1, num_grid - 1);

    for k2 = 1:(num_grid - 1)
        % Channel loss (eta1 = 1 - eta) and transmissivity (eta)
        eta1 = (del + (k2 - 1) / (num_grid - 1) * (1 - 2 * del)) / (2^scaling * n);
        eta  = 1 - eta1;
        N3   = (1 - eta) * N2;

        % Solve quadratic equation for the squeezing threshold parameter zz
        A  = 4 * eta^2 * N3^2 - 4 * (n - m) * m / n^2 * (-q + p)^2 * eta^2;
        B  = 4 * eta * N3 * (eta^2 + N3^2) - 2 * eta * N3 * (q^2 + p^2);
        C  = (eta^2 + N3^2 - p^2) * (eta^2 + N3^2 - q^2) ...
             + 4 * (n - m) * m / n^2 * (p - q)^2 * eta^2;
        zz = (-B - sqrt(B^2 - 4 * A * C)) / (2 * A);

        if zz < 1
            y(k2) = 0;
            z(k2) = 0;
        else
            y(k2) = real(sqrt((zz - 1) / (zz + 1)));
            e2r   = (1 + y(k2)) / (1 - y(k2));

            % Covariance matrix entries before and after the lossy channel
            a1 = (m * e2r + (n - m) / e2r) / n;
            b1 = (m / e2r + (n - m) * e2r) / n;
            c1 = sqrt((n - m) * m) / n * (e2r - 1 / e2r);

            a2 = eta * a1 + N3;
            b2 = eta * b1 + N3;
            c2 = eta * c1;

            % Check validity condition for the certification boundary
            beta1 = 1 / (b2 * c2) / (1 - 1 / q) * (1 - a2 * b2 + c2^2 / q);
            beta2 = (c2 + b2 * beta1) / (a2 + c2 * beta1) / q;
            beta  = beta1 * beta2;

            if q == 0
                z(k2) = min(1, m * abs(c2^2 / (a2 * b2)));
            else
                z(k2) = min(1, m * abs(beta));
            end

            if z(k2) == 1
                y(k2) = 1;
            end
        end

        x(k2) = eta1;
    end
end

function res = combinatorial_ratio(n, m)
% COMBINATORIAL_RATIO Overflow-safe evaluation of the combinatorial ratio
% for balanced bipartitions (k0 = floor(n/2)) at large mode numbers n.

    k0    = fix(n / 2);
    term1 = (k0 / n) * prod((n - k0 - (0:m-1)) ./ (n - 1 - (0:m-1)));
    term2 = ((n - k0) / n) * prod((k0 - (0:m-1)) ./ (n - 1 - (0:m-1)));
    res   = term1 + term2;
end
