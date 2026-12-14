%% Homework IACV 2026/27

%% Point 2: image of the symmetry axis of each drawing
% The midpoint M of every segment P-P' lies on the symmetry axis. The
% midpoint is not preserved by the projection, but the cross ratio is:
% the image m of the midpoint is the harmonic conjugate of the vanishing
% point v with respect to p and p' (CR = -1). The image of the axis is
% the line that best fits the points m.
% Check (section 4): a second estimate of each axis, from intersections
% of symmetric lines, that does not use v.
% Uses the results of point1.m (run it first).
% Functions are in scripts/utils.
% Figures and numerical results are saved in results/point2/<imgName>.

clear; close all; clc;

%% 0. Settings and Initialization
imgName = 'img2';      % image to process: data/<imgName>.jpg
colors = {'r', 'b'};    % red = painting, blue = house
names = {'painting', 'house'};

% Project folder = parent of the "scripts" folder that contains this file
scriptDir = fileparts(which('point2'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));

im = imread(fullfile(root, 'data', [imgName, '.jpg']));
[h, w, ~] = size(im);
load(fullfile(root, 'results', 'point1', imgName, 'point1_results.mat'), 'P', 'Q', 'v1', 'v2');
v = [v1, v2];           % vanishing point of the segments of drawing k
outDir = fullfile(root, 'results', 'point2', imgName);
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Images of the midpoints
% harmonic_midpoints (utils): if v = a*p + b*p', the harmonic conjugate
% of v with respect to p and p' is m = a*p - b*p'.
M = cell(1, 2);         % M{k}: 3 x n images of the midpoints of drawing k
for k = 1:2
    M{k} = harmonic_midpoints(P{k}, Q{k}, v(:, k));
end

%% 2. Image of the symmetry axes
% fit_line (lab function, utils): line that best fits the midpoints (svd
% on the points normalised with normalise2dpts), scaled so that
% a^2 + b^2 = 1. dM{k} = distances of the midpoints from the axis [pixels],
% computed here as |l'*m| (the midpoints have third coordinate 1).
% NOTE: the second output of the lab fit_line is the matrix of singular
% values of the svd, not the distances, so only the first output is used.
axisLines = zeros(3, 2);    % column k = image of the symmetry axis of drawing k
dM = cell(1, 2);
for k = 1:2
    axisLines(:, k) = fit_line(M{k});
    dM{k} = abs(axisLines(:, k)' * M{k});
    fprintf('axis %-8s = [%.4g  %.4g  %.4g]\n', names{k}, axisLines(:, k));
end

%% 3. Figure: segments, midpoints and symmetry axes
figure(1); imshow(im); hold on;
for k = 1:2
    plot([P{k}(1,:); Q{k}(1,:)], [P{k}(2,:); Q{k}(2,:)], '-', 'Color', colors{k}, 'LineWidth', 1);
    draw_line(axisLines(:, k), [1 w], 'Color', colors{k}, 'LineWidth', 1.5);
end
plot_pairs(P, Q, colors);
plot_crosses([M{:}]);
title('Midpoints m from CR(p, p''; m, v) = -1 (yellow x) and fitted axes');
exportgraphics(gca, fullfile(outDir, '1_symmetry_axes.png'));

%% 4. Check: second estimate of the axes from symmetric lines
% The reflection maps the line P_i P_j onto P'_i P'_j, so they meet on the
% axis; the same holds for P_i P'_j and P'_i P_j. Incidence survives the
% projection, so in the image
%   x = (p_i x p_j) x (p'_i x p'_j),   y = (p_i x p'_j) x (p'_i x p_j)
% are points of the axis (axis_points_from_pairs, utils; points very far
% from the image, from almost parallel lines, are discarded).
% These points do not use v: the line fitted through them (fit_line, lab)
% is a second estimate of the axis, compared with the one of section 2.
% idx{k}(:, c) = [i; j; t] tells which pairs (and which lines, t) give X{k}(:, c).
X = cell(1, 2);
idx = cell(1, 2);
dX = cell(1, 2);                % distances of X from the axis of section 4 [px]
axisCheck = zeros(3, 2);        % column k = axis of drawing k from the intersections
angDiff = zeros(1, 2);          % angle between the two estimates [deg]
dMC = cell(1, 2);               % distances of the midpoints from axisCheck [px]
for k = 1:2
    [X{k}, idx{k}] = axis_points_from_pairs(P{k}, Q{k}, [w/2; h/2], max(w, h));
    axisCheck(:, k) = fit_line(X{k});
    dX{k} = abs(axisCheck(:, k)' * X{k});    % X has third coordinate 1
    a = real(computeEuclideanAngles(axisLines(:, k), axisCheck(:, k)));  % lab, 0..180
    angDiff(k) = min(a, 180 - a);   % angle between two lines, 0..90
    dMC{k} = abs(axisCheck(:, k)' * M{k});
    fprintf('%-8s check: %d points, angle between the axes %.2f deg, midpoints from check axis: median %.1f px\n', ...
        names{k}, size(X{k}, 2), angDiff(k), median(dMC{k}));
end

%% 4a. Figure: the check method on one example per drawing (zoom)
figure(2); set(gcf, 'Position', [500 300 800 500]);
for k = 1:2
    subplot(1, 2, k);
    plot_example(im, P{k}, Q{k}, X{k}, idx{k}, colors{k}, names{k});
end
sgtitle('Check: symmetric lines meet on the axis (yellow x)');
exportgraphics(gcf, fullfile(outDir, '2_check_method.png'));

%% 4b. Figure: all intersections and the axes fitted through them
[xl, yl] = zoom_limits([P{:}, Q{:}, X{:}], 40);
figure(3); imshow(im); hold on;
for k = 1:2
    draw_line(axisCheck(:, k), xl, 'Color', colors{k}, 'LineWidth', 1.5);
end
plot_crosses([X{:}]);
axis([xl yl]);
title('Check: intersections of symmetric lines (yellow x) and fitted axes');
exportgraphics(gca, fullfile(outDir, '3_check_axes.png'));

%% 4c. Figure: comparison of the two estimates of each axis
figure(4); imshow(im); hold on;
for k = 1:2
    h1 = draw_line(axisLines(:, k), xl, 'm--', 'LineWidth', 3);
    h2 = draw_line(axisCheck(:, k), xl, 'g--', 'LineWidth', 1.2);
end
axis([xl yl]);
legend([h1, h2], {'midpoints, CR = -1', 'intersections of symmetric lines'}, 'Location', 'southwest');
title(sprintf('Axes from both methods: angle %.2f deg (painting), %.2f deg (house)', angDiff));
exportgraphics(gca, fullfile(outDir, '4_axes_comparison.png'));

%% 5. Save the numerical results
% .mat: arrays to load in the next points (homogeneous pixel coordinates,
% lines with a^2 + b^2 = 1). .txt: the same values in readable form.
axis1 = axisLines(:, 1);
axis2 = axisLines(:, 2);
save(fullfile(outDir, 'point2_results.mat'), 'M', 'axis1', 'axis2', 'X', 'axisCheck', 'angDiff');

fid = fopen(fullfile(outDir, 'point2_results.txt'), 'w');
fprintf(fid, 'Point 2 - %s (pixel coordinates, lines with a^2+b^2 = 1)\n\n', imgName);
for k = 1:2
    fprintf(fid, 'axis %d (%s), from the midpoints     = [%.6e  %.6e  %.6e]\n', k, names{k}, axisLines(:, k));
    fprintf(fid, '   midpoint distances from it [px]: %s\n', mat2str(dM{k}, 2));
    fprintf(fid, 'axis %d (%s), from the intersections = [%.6e  %.6e  %.6e]\n', k, names{k}, axisCheck(:, k));
    fprintf(fid, '   %d intersections, distances from it [px]: median %.1f, max %.1f\n', ...
        size(X{k}, 2), median(dX{k}), max(dX{k}));
    fprintf(fid, '   angle between the two axes: %.2f deg\n', angDiff(k));
    fprintf(fid, '   midpoint distances from the axis of the intersections [px]: median %.1f, max %.1f\n\n', ...
        median(dMC{k}), max(dMC{k}));
end
fprintf(fid, 'Images of the midpoints m (x, y):\n');
for k = 1:2
    for i = 1:size(M{k}, 2)
        fprintf(fid, '%-8s %d: (%8.2f, %8.2f)\n', names{k}, i, M{k}(1:2, i));
    end
end
fprintf(fid, '\nIntersections of symmetric lines x (x, y):\n');
for k = 1:2
    for c = 1:size(X{k}, 2)
        fprintf(fid, '%-8s pairs %d,%d (lines %d): (%9.2f, %9.2f)\n', names{k}, idx{k}(:, c), X{k}(1:2, c));
    end
end
fclose(fid);
fprintf('Results saved in %s\n', outDir);

%% Local functions (plotting only)

function plot_crosses(X)
% Points X (3 x n) as yellow crosses.
plot(X(1,:), X(2,:), 'yx', 'MarkerSize', 10, 'LineWidth', 2);
end

function [xl, yl] = zoom_limits(X, margin)
% Axis limits that contain all the points X (3 x n) plus a margin [px].
xl = [min(X(1,:)) - margin, max(X(1,:)) + margin];
yl = [min(X(2,:)) - margin, max(X(2,:)) + margin];
end

function h = draw_through(a, b, x, color)
% Line through the points a and b, drawn up to their intersection x
% (polyline a -> x -> b, so the whole stretch is covered).
h = plot([a(1), x(1), b(1)], [a(2), x(2), b(2)], color, 'LineWidth', 1.5);
end

function plot_example(im, P, Q, X, idx, color, name)
% Zoom on one example of the check for one drawing. The example is the
% couple of pairs i, j whose two intersections (columns c1, c2 of X)
% stay closest to the points, so that the zoom is readable.
best = inf;
for c1 = find(idx(3, :) == 1)
    i = idx(1, c1);
    j = idx(2, c1);
    c2 = find(idx(1, :) == i & idx(2, :) == j & idx(3, :) == 2);
    if isempty(c2), continue; end
    Z = [P(:, [i j]), Q(:, [i j]), X(:, [c1 c2])];
    boxSize = max(max(Z(1:2, :), [], 2) - min(Z(1:2, :), [], 2));
    if boxSize < best
        best = boxSize;
        ex = [i, j, c1, c2];
    end
end
i = ex(1);  j = ex(2);
x = X(:, ex(3));            % P_i P_j meets P'_i P'_j
y = X(:, ex(4));            % P_i P'_j meets P'_i P_j

imshow(im); hold on;
h1 = draw_through(P(:, i), P(:, j), x, 'c');
draw_through(Q(:, i), Q(:, j), x, 'c');
h2 = draw_through(P(:, i), Q(:, j), y, 'm');
draw_through(Q(:, i), P(:, j), y, 'm');
plot_pairs({P}, {Q}, {color});
plot_crosses(X);
[xl, yl] = zoom_limits([P(:, [i j]), Q(:, [i j]), x, y], 40);
axis([xl yl]);
legend([h1, h2], {'P_iP_j and P''_iP''_j', 'P_iP''_j and P''_iP_j'}, 'Location', 'southoutside');
title(sprintf('%s: pairs i = %d, j = %d', name, i, j));
end
