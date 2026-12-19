%% Homework IACV 2026/27

%% Point 1 (automatic): vanishing line of the ground plane
% Same theory as point1.m, but the symmetric pairs are found automatically:
%   1. a polygon is drawn by hand around each drawing (saved in data/roi_<img>.mat);
%   2. SIFT on the image and on its mirrored copy gives candidate pairs;
%   3. for each drawing, RANSAC keeps the pairs inside its polygon that
%      agree with one reflection about an axis (harmonic homology).
% Then v1, v2 = common points of the segments of each drawing, l_inf = v1 x v2.
% Output: data/pairs_auto_<img>.mat and results/point1_auto/<img>.

clear; close all; clc;

%% 0. Settings
imgName = 'img2';       % image: data/<imgName>.jpg
redoRoi = false;        % true = draw the polygons again

% SIFT
useResize = true;       % true = SIFT on a smaller copy (fast); false = full image
scale = 0.5;            % size of the smaller copy
minLen = 200;           % [px] min length of P-P' (raise if there are very short segments)

% RANSAC
thr = 6;                % [px] max transfer error of an inlier
                        % (lower: fewer wrong pairs; higher: more inliers)
nIter = 5000;           % random samples
minDist = 250;          % [px] min distance between the 2 pairs of a sample
                        % (lower it if a drawing is small)

% Selection and display
nSel = 30;              % pairs per drawing passed to point 2
dupTol = 10;            % [px] pairs closer than this are the same pair
colors = {'r', 'b'};    % red = painting, blue = house
names = {'painting', 'house'};
rng(0);                 % same result at every run

scriptDir = fileparts(which('point1_auto'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));

im = imread(fullfile(root, 'data', [imgName, '.jpg']));
outDir = fullfile(root, 'results', 'point1_auto', imgName);
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Polygon around each drawing (4 corners + Done)
roi = select_roi(im, names, colors, ...
    fullfile(root, 'data', ['roi_', imgName, '.mat']), redoRoi);

figure(6); imshow(im); hold on;
for k = 1:2
    patch(roi{k}(:, 1), roi{k}(:, 2), colors{k}, 'FaceAlpha', 0.2, ...
        'EdgeColor', colors{k}, 'LineWidth', 1.5);
end
title('Search areas: painting (red), house (blue)');
exportgraphics(gca, fullfile(outDir, '0_search_areas.png'));

%% 2. Symmetric pairs: mirrored SIFT + RANSAC in each polygon
% Pall, Qall = all the inliers (used for v); P, Q = nSel well spread pairs.
% Aout, Bout = candidates in the polygon rejected by RANSAC (figure 7).
[A, B] = mirrored_sift_pairs(im, minLen, useResize, scale);
fprintf('Candidate pairs: %d\n', size(A, 2));

Pall = cell(1, 2);  Qall = cell(1, 2);
P = cell(1, 2);     Q = cell(1, 2);
Aout = cell(1, 2);  Bout = cell(1, 2);
for k = 1:2
    inRoi = inpolygon(A(1,:), A(2,:), roi{k}(:,1), roi{k}(:,2)) & ...
            inpolygon(B(1,:), B(2,:), roi{k}(:,1), roi{k}(:,2));
    Ak = A(:, inRoi);
    Bk = B(:, inRoi);
    in = ransac_symmetry(Ak, Bk, thr, nIter, minDist);
    Aout{k} = Ak(:, ~in);
    Bout{k} = Bk(:, ~in);
    [Pall{k}, Qall{k}, sel] = clean_pairs(Ak(:, in), Bk(:, in), nSel, dupTol);
    P{k} = Pall{k}(:, sel);
    Q{k} = Qall{k}(:, sel);
    fprintf('%-8s %d pairs in the polygon, %d inliers, %d without repetitions, %d selected\n', ...
        names{k}, sum(inRoi), sum(in), size(Pall{k}, 2), numel(sel));
end
save(fullfile(root, 'data', ['pairs_auto_', imgName, '.mat']), 'P', 'Q', 'Pall', 'Qall');

%% 2a. Figure 1: inliers (yellow x) and selected pairs (o)
figure(1); imshow(im); hold on;
for k = 1:2
    plot(roi{k}([1:end, 1], 1), roi{k}([1:end, 1], 2), '--', 'Color', [0.5 0.5 0.5]);
end
X = [Pall{:}, Qall{:}];
plot(X(1,:), X(2,:), 'yx', 'MarkerSize', 5);
plot_pairs(P, Q, colors);
title(sprintf('Polygons (grey), RANSAC inliers (yellow x), %d selected pairs per drawing (o)', nSel));
exportgraphics(gca, fullfile(outDir, '1_points_auto.png'));

%% 2b. Figure 7: what RANSAC keeps (colour) and rejects (grey)
figure(7); imshow(im); hold on;
for k = 1:2
    plot([Aout{k}(1,:); Bout{k}(1,:)], [Aout{k}(2,:); Bout{k}(2,:)], '-', 'Color', [0.6 0.6 0.6]);
    plot([Pall{k}(1,:); Qall{k}(1,:)], [Pall{k}(2,:); Qall{k}(2,:)], '-', 'Color', colors{k});
end
title(sprintf('RANSAC in the polygons: inliers (colour), rejected pairs (grey), transfer error < %g px', thr));
exportgraphics(gca, fullfile(outDir, '6_ransac_check.png'));

%% 2c. Figure 5: selected matches, image (left) and mirrored image (right)
w = size(im, 2);
figure(5); imshow([im, fliplr(im)]); hold on;
for k = 1:2
    xm = 2*w + 1 - Q{k}(1, :);          % P' in the mirrored image
    plot([P{k}(1,:); xm], [P{k}(2,:); Q{k}(2,:)], '-', 'Color', colors{k});
    plot(P{k}(1,:), P{k}(2,:), 'o', xm, Q{k}(2,:), 'o', 'Color', colors{k});
end
title('Selected pairs: P in the image (left), P'' in the mirrored image (right)');
exportgraphics(gca, fullfile(outDir, '5_mirrored_matches.png'));

%% 2d. Figure 2: segments P-P' of the selected pairs
figure(2); imshow(im); hold on;
for k = 1:2
    plot([P{k}(1,:); Q{k}(1,:)], [P{k}(2,:); Q{k}(2,:)], '-', ...
        'Color', colors{k}, 'LineWidth', 1.5);
end
plot_pairs(P, Q, colors);
title('Segments P-P'' between the selected pairs');
exportgraphics(gca, fullfile(outDir, '2_segments_auto.png'));

%% 3. Vanishing point of each drawing (all the inliers)
% ang = angle [deg] between each segment and the direction towards v
v = zeros(3, 2);
ang = cell(1, 2);
for k = 1:2
    [v(:, k), ang{k}] = vanishing_point(Pall{k}, Qall{k});
    fprintf('%-8s %3d pairs, v = (%.1f, %.1f), mean residual angle %.3f deg\n', ...
        names{k}, size(Pall{k}, 2), v(1:2, k), mean(ang{k}));
end

%% 4. Vanishing line = line through v1 and v2
l_inf = segToLine([v(1:2, 1)'; v(1:2, 2)']);
fprintf('l_inf = [%.3g  %.3g  %.3g]\n', l_inf);

figure(3);
plot_vanishing(im, P, Q, v, colors);
title(sprintf('Vanishing points v_1 (painting) and v_2 (house), from all the %d + %d inliers', ...
    size(Pall{1}, 2), size(Pall{2}, 2)));
exportgraphics(gca, fullfile(outDir, '3_vanishing_points_auto.png'));

figure(4);
xl = plot_vanishing(im, P, Q, v, colors);
draw_line(l_inf, xl, 'g', 'LineWidth', 1.5);
title('Vanishing line l''_\infty of the ground plane (green)');
exportgraphics(gca, fullfile(outDir, '4_vanishing_line_auto.png'));

%% 5. Save the results (same variable names as point1.m)
v1 = v(:, 1);
v2 = v(:, 2);
save(fullfile(outDir, 'point1_auto_results.mat'), ...
    'P', 'Q', 'Pall', 'Qall', 'v1', 'v2', 'l_inf', 'ang');

fid = fopen(fullfile(outDir, 'point1_auto_results.txt'), 'w');
fprintf(fid, 'Point 1 auto (mirrored SIFT + RANSAC) - %s (pixel coordinates)\n\n', imgName);
fprintf(fid, 'v1 (painting) = [%.4f  %.4f  %.4f]\n', v1);
fprintf(fid, 'v2 (house)    = [%.4f  %.4f  %.4f]\n', v2);
fprintf(fid, 'l_inf         = [%.6e  %.6e  %.6e]\n\n', l_inf);
for k = 1:2
    fprintf(fid, '%-8s %3d pairs, residual angle [deg]: mean %.3f, max %.3f\n', ...
        names{k}, numel(ang{k}), mean(ang{k}), max(ang{k}));
end
fprintf(fid, '\nSelected pairs, P (x, y) -> P'' (x, y):\n');
for k = 1:2
    for i = 1:size(P{k}, 2)
        fprintf(fid, '%-8s %3d: (%8.2f, %8.2f) -> (%8.2f, %8.2f)\n', ...
            names{k}, i, P{k}(1:2, i), Q{k}(1:2, i));
    end
end
fclose(fid);
fprintf('Results saved in %s\n', outDir);
