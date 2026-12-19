%% Homework IACV 2026/27

%% Point 2: image of the symmetry axis of each drawing
% On the plane the midpoint M of P-P' lies on the axis. The projection does
% not keep midpoints but keeps the cross ratio: the image m of the midpoint
% satisfies CR(p, p'; m, v) = -1. The axis is the line fitted to the points m.
% Check (section 4): a second estimate of each axis from intersections of
% symmetric lines, without v.
% Input: results of point1.m or point1_auto.m (same image).
% Output: results/point2/<img> (clicked) or results/point2_auto/<img> (auto).

clear; close all; clc;

%% 0. Settings
imgName = 'img1';       % image: data/<imgName>.jpg
useAuto = true;         % true = pairs of point1_auto.m, false = clicked pairs of point1.m
minPairDist = 200;      % [px] check: use pairs i, j only if P_i, P_j are this far apart
colors = {'r', 'b'};    % red = painting, blue = house
names = {'painting', 'house'};

scriptDir = fileparts(which('point2'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));

im = imread(fullfile(root, 'data', [imgName, '.jpg']));
[h, w, ~] = size(im);
[~, p1File] = result_path(root, 'point1', imgName, useAuto);
if ~exist(p1File, 'file'), error('Missing %s: run point 1 first', p1File); end
load(p1File, 'P', 'Q', 'v1', 'v2');
v = [v1, v2];
[outDir, outFile, tag] = result_path(root, 'point2', imgName, useAuto);
if ~exist(outDir, 'dir'), mkdir(outDir); end
fprintf('%s, %s pairs: loaded %s\n', imgName, tag, p1File);

%% 1. Images of the midpoints (harmonic conjugates of v)
M = cell(1, 2);
for k = 1:2
    M{k} = harmonic_midpoints(P{k}, Q{k}, v(:, k));
end

%% 2. Image of the symmetry axes: line fitted to the midpoints
% fit_line returns a^2 + b^2 = 1, so |l'*m| = distance of m from l [px]
axisLines = zeros(3, 2);    % column k = axis of drawing k
dM = cell(1, 2);
for k = 1:2
    axisLines(:, k) = fit_line(M{k});
    dM{k} = abs(axisLines(:, k)' * M{k});
    fprintf('axis %-8s = [%.4g  %.4g  %.4g]\n', names{k}, axisLines(:, k));
end

%% 3. Figure: segments, midpoints and axes
figure(1); imshow(im); hold on;
for k = 1:2
    plot([P{k}(1,:); Q{k}(1,:)], [P{k}(2,:); Q{k}(2,:)], '-', 'Color', colors{k}, 'LineWidth', 1);
    draw_line(axisLines(:, k), [1 w], 'Color', colors{k}, 'LineWidth', 1.5);
end
plot_pairs(P, Q, colors);
plot_crosses([M{:}]);
title('Images of the midpoints m, CR(p, p''; m, v) = -1 (yellow x), and axes fitted to them');
exportgraphics(gca, fullfile(outDir, '1_symmetry_axes.png'));

%% 4. Check: axes from intersections of symmetric lines (no v)
% x = (p_i x p_j) x (p'_i x p'_j) and y = (p_i x p'_j) x (p'_i x p_j)
% lie on the axis.
X = cell(1, 2);
idx = cell(1, 2);               % idx{k}(:, c) = [i; j; t]: pairs and lines of X{k}(:, c)
dX = cell(1, 2);                % distances of X from axisCheck [px]
axisCheck = zeros(3, 2);        % column k = axis of drawing k from the intersections
angDiff = zeros(1, 2);          % angle between the two estimates [deg]
dMC = cell(1, 2);               % distances of the midpoints from axisCheck [px]
for k = 1:2
    [X{k}, idx{k}] = axis_points_from_pairs(P{k}, Q{k}, [w/2; h/2], max(w, h), minPairDist);
    axisCheck(:, k) = fit_line(X{k});
    dX{k} = abs(axisCheck(:, k)' * X{k});
    a = real(computeEuclideanAngles(axisLines(:, k), axisCheck(:, k)));
    angDiff(k) = min(a, 180 - a);
    dMC{k} = abs(axisCheck(:, k)' * M{k});
    fprintf('%-8s check: %d points, angle between the axes %.2f deg, midpoints from check axis: median %.1f px\n', ...
        names{k}, size(X{k}, 2), angDiff(k), median(dMC{k}));
end

%% 4a. Figure: one example of the check per drawing
figure(2); set(gcf, 'Position', [500 300 800 500]);
for k = 1:2
    subplot(1, 2, k);
    plot_example(im, P{k}, Q{k}, X{k}, idx{k}, colors{k}, names{k});
end
sgtitle('Check: symmetric lines meet on the axis (yellow x = all the intersections)');
exportgraphics(gcf, fullfile(outDir, '2_check_method.png'));

%% 4b. Figure: all the intersections and their axes
[xl, yl] = zoom_limits([P{:}, Q{:}, X{:}], 40);
figure(3); imshow(im); hold on;
for k = 1:2
    draw_line(axisCheck(:, k), xl, 'Color', colors{k}, 'LineWidth', 1.5);
end
plot_crosses([X{:}]);
axis([xl yl]);
title('Check: intersections of symmetric lines (yellow x) and axes fitted to them');
exportgraphics(gca, fullfile(outDir, '3_check_axes.png'));

%% 4c. Figure: the two estimates of each axis
figure(4); imshow(im); hold on;
for k = 1:2
    h1 = draw_line(axisLines(:, k), xl, 'm--', 'LineWidth', 3);
    h2 = draw_line(axisCheck(:, k), xl, 'g--', 'LineWidth', 1.2);
end
axis([xl yl]);
legend([h1, h2], {'midpoints, CR = -1', 'intersections of symmetric lines'}, 'Location', 'southwest');
title(sprintf('Axes from both methods, angle between them: %.2f deg (painting), %.2f deg (house)', angDiff));
exportgraphics(gca, fullfile(outDir, '4_axes_comparison.png'));

%% 5. Save the results (lines with a^2 + b^2 = 1)
axis1 = axisLines(:, 1);
axis2 = axisLines(:, 2);
save(outFile, 'M', 'axis1', 'axis2', 'X', 'axisCheck', 'angDiff');

fid = fopen(strrep(outFile, '.mat', '.txt'), 'w');
fprintf(fid, 'Point 2 - %s, %s pairs (pixel coordinates, lines with a^2+b^2 = 1)\n\n', imgName, tag);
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

%% Local functions (figures)

function plot_crosses(X)
% Points X (3 x n) as yellow crosses.
plot(X(1,:), X(2,:), 'yx', 'MarkerSize', 5, 'LineWidth', 1);
end

function [xl, yl] = zoom_limits(X, margin)
% Axis limits that contain all the points X (3 x n) plus a margin [px].
xl = [min(X(1,:)) - margin, max(X(1,:)) + margin];
yl = [min(X(2,:)) - margin, max(X(2,:)) + margin];
end

function h = draw_through(a, b, x, color)
% Line through a and b, drawn up to the intersection x.
h = plot([a(1), x(1), b(1)], [a(2), x(2), b(2)], color, 'LineWidth', 1.5);
end

function plot_example(im, P, Q, X, idx, color, name)
% Zoom on one example of the check: the pairs i, j whose two
% intersections stay closest to the points.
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
