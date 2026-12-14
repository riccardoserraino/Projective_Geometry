%% Homework IACV 2026/27

%% Point 1: vanishing line of the ground plane
% The segment joining two symmetric points is perpendicular to the
% symmetry axis, so all the segments of one drawing are parallel and in
% the image they meet in a vanishing point. Each drawing gives one
% vanishing point (v1, v2) and the vanishing line is l_inf = v1 x v2.
% Optional (useHarris = 1): the clicks are refined with Harris corners.
% Functions are in scripts/utils.
% Figures and numerical results are saved in results/point1/<imgName>.

clear; close all; clc;

%% 0. Settings and Initialization

imgName = 'img1';      % image to process: data/<imgName>.jpg
useHarris = 1;          % 1 = refine the clicks with Harris corners (section 1b)
harrisR = 6;            % half size of the Harris search window [pixels]
nPairs = 6;             % symmetric pairs per drawing (used only when clicking)
editPoints = 0;         % 1 = open the saved points to zoom and drag them, then overwrite the file
colors = {'r', 'b'};    % red = painting, blue = house
names = {'painting', 'house'};

% Project folder = parent of the "scripts" folder that contains this file
scriptDir = fileparts(which('point1'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));

im = imread(fullfile(root, 'data', [imgName, '.jpg']));
[h, w, ~] = size(im);
outDir = fullfile(root, 'results', 'point1', imgName);
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Click the symmetric pairs (or load the saved ones)
% The clicks are saved in data/pairs_<imgName>.mat: the next runs load them
% and skip the clicking. Delete that file to click again.
% editPoints = 1: the saved points are shown as draggable points (zoom in,
% drag them, press Done) and the file is overwritten with the new positions.
pairsFile = fullfile(root, 'data', ['pairs_', imgName, '.mat']);
if exist(pairsFile, 'file')
    load(pairsFile, 'P', 'Q');
    if editPoints
        [P, Q] = click_pairs(im, size(P{1}, 2), colors, names, P, Q); %#ok<UNRCH> (editPoints is a setting)
        save(pairsFile, 'P', 'Q');
    end
else
    [P, Q] = click_pairs(im, nPairs, colors, names);
    save(pairsFile, 'P', 'Q');
end

%% 1a. OPTIONAL: refine the clicks with Harris corners
% detectHarrisFeatures (Computer Vision Toolbox) finds the Harris corners,
% with sub-pixel position, in the region around the clicked points (ROI).
% Each point is moved to the strongest corner within harrisR pixels
% (snap_to_harris). A pair is moved only if BOTH its points find a
% corner: moving only one point breaks the symmetry of the pair.
P0 = P;  Q0 = Q;        % clicked points, kept for the comparison
if useHarris
    X = [P0{:}, Q0{:}];
    x1 = max(floor(min(X(1,:))) - 20, 1);   x2 = min(ceil(max(X(1,:))) + 20, w);
    y1 = max(floor(min(X(2,:))) - 20, 1);   y2 = min(ceil(max(X(2,:))) + 20, h);
    corners = detectHarrisFeatures(rgb2gray(im), 'ROI', [x1, y1, x2 - x1, y2 - y1]);
    for k = 1:2
        for i = 1:size(P{k}, 2)
            [p, okP] = snap_to_harris(corners, P0{k}(:, i), harrisR);
            [q, okQ] = snap_to_harris(corners, Q0{k}(:, i), harrisR);
            if okP && okQ
                P{k}(:, i) = p;
                Q{k}(:, i) = q;
            end
        end
    end
end
pointType = {'clicked', 'Harris'};
used = pointType{useHarris + 1};    % name of the points used from here on

%% 1b. Figure 1: clicked points (yellow x) and Harris points (o)
% With useHarris = 0 only the clicked points are shown (o).
% The clicks are drawn last, larger and in yellow: the Harris points are
% only a few pixels away and would hide them.
figure(1); imshow(im); hold on;
plot_pairs(P, Q, colors);
if useHarris
    X0 = [P0{:}, Q0{:}];
    plot(X0(1,:), X0(2,:), 'yx', 'MarkerSize', 10, 'LineWidth', 1.5);
end
titles = {'Clicked points i, i''', 'Clicked points (yellow x) and Harris points (o)'};
title(titles{useHarris + 1});
exportgraphics(gca, fullfile(outDir, '1_points.png'));

%% 1c. Figure 2: segments P-P' between the points used
figure(2); imshow(im); hold on;
for k = 1:2
    plot([P{k}(1,:); Q{k}(1,:)], [P{k}(2,:); Q{k}(2,:)], '-', ...
        'Color', colors{k}, 'LineWidth', 1.5);
end
plot_pairs(P, Q, colors);
title(['Segments between the ', used, ' points']);
exportgraphics(gca, fullfile(outDir, '2_segments.png'));

%% 2. Vanishing point of each drawing
% vanishing_point (utils): line through P and P' is l = P x P', all the
% lines of one drawing should pass through v (l'*v = 0). With click errors
% v is the least squares solution (svd), divided by v(3) as in the labs.
% ang = angle [deg] between each line and the line from P to v: it shows
% how well each pair agrees with the others (0 = perfect).
v = zeros(3, 2);
ang = cell(1, 2);       % residual angles of the points used
ang0 = cell(1, 2);      % residual angles of the clicked points
for k = 1:2
    [v(:, k), ang{k}] = vanishing_point(P{k}, Q{k});
    [~, ang0{k}] = vanishing_point(P0{k}, Q0{k});
end
fprintf('v1 = (%.1f, %.1f)   v2 = (%.1f, %.1f)\n', v(1:2, :));
for k = 1:2
    fprintf('%-8s mean residual angle: clicked %.3f deg, %s %.3f deg\n', ...
        names{k}, mean(ang0{k}), used, mean(ang{k}));
end

%% 3. Vanishing line = line through v1 and v2
l_inf = segToLine([v(1:2, 1)'; v(1:2, 2)']);   % lab function (v(3) = 1)
fprintf('l_inf = [%.3g  %.3g  %.3g]\n', l_inf);

%% 3a. Figures 3 and 4: vanishing points and vanishing line
% Both figures: segments P-P' (solid), each extended up to the vanishing
% point of its drawing (dashed), and the vanishing points.
% Figure 4 adds the vanishing line (draw_line, utils).
% The view contains the image and both vanishing points (+5% margin):
% they can be far away (img2: about 9 images), the image then looks small.
xl = [min([1, v(1,:)]), max([w, v(1,:)])];
yl = [min([1, v(2,:)]), max([h, v(2,:)])];
xl = xl + [-1 1] * 0.05 * diff(xl);
yl = yl + [-1 1] * 0.05 * diff(yl);
for f = 3:4
    figure(f); imshow(im); hold on;
    for k = 1:2
        n = size(P{k}, 2);
        plot([P{k}(1,:); Q{k}(1,:)], [P{k}(2,:); Q{k}(2,:)], '-', ...
            'Color', colors{k}, 'LineWidth', 1.5);
        plot([P{k}(1,:); v(1,k)*ones(1,n)], [P{k}(2,:); v(2,k)*ones(1,n)], ...
            '--', 'Color', colors{k});
        plot(v(1,k), v(2,k), 'o', 'MarkerSize', 6, 'MarkerFaceColor', colors{k});
    end
    axis on; axis([xl, yl]);
    if f == 3
        title('Vanishing points v_1 (painting) and v_2 (house)');
        exportgraphics(gca, fullfile(outDir, '3_vanishing_points.png'));
    else
        draw_line(l_inf, xl, 'g', 'LineWidth', 1.5);    % across the whole view
        title('Vanishing line l''_\infty of the ground plane (green)');
        exportgraphics(gca, fullfile(outDir, '4_vanishing_line.png'));
    end
end

%% 4. Save the numerical results
% .mat: arrays to load in point2.m (P, Q = points used, P0, Q0 = clicks).
% .txt: the same values in readable form, for the report.
v1 = v(:, 1);
v2 = v(:, 2);
save(fullfile(outDir, 'point1_results.mat'), 'P', 'Q', 'P0', 'Q0', ...
    'v1', 'v2', 'l_inf', 'ang', 'useHarris');

fid = fopen(fullfile(outDir, 'point1_results.txt'), 'w');
fprintf(fid, 'Point 1 - %s (pixel coordinates, homogeneous)\n', imgName);
fprintf(fid, 'Harris refinement: %d (window %d px)\n\n', useHarris, harrisR);
fprintf(fid, 'v1 (painting) = [%.4f  %.4f  %.4f]\n', v1);
fprintf(fid, 'v2 (house)    = [%.4f  %.4f  %.4f]\n', v2);
fprintf(fid, 'l_inf         = [%.6e  %.6e  %.6e]\n\n', l_inf);
fprintf(fid, 'Residual angles [deg] (clicked -> used):\n');
for k = 1:2
    fprintf(fid, '%-8s %s -> %s\n', names{k}, mat2str(ang0{k}, 2), mat2str(ang{k}, 2));
end
fprintf(fid, '\nSymmetric pairs used, P (x, y) -> P'' (x, y):\n');
for k = 1:2
    for i = 1:size(P{k}, 2)
        fprintf(fid, '%-8s %d: (%8.2f, %8.2f) -> (%8.2f, %8.2f)\n', ...
            names{k}, i, P{k}(1:2, i), Q{k}(1:2, i));
    end
end
fclose(fid);
fprintf('Results saved in %s\n', outDir);
