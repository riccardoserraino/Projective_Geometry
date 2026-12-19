%% Homework IACV 2026/27

%% Point 3: Euclidean rectification of the ground plane
% Stratified rectification:
%  1. affine step H_a: l_inf (point 1) is sent to [0 0 1] -> parallelism back;
%  2. metric step H_m: each segment P-P' is perpendicular to its axis
%     (point 2); these right angles give C*_inf and H_m -> angles back.
%  H_r = H_m * H_a maps the image to the ground plane up to a similarity.
% On the rectified plane: (i) angle between the two axes, (ii) coordinates
% of the pairs (origin = intersection of the axes, x along the painting axis).
% Input: points 1 and 2 with the same imgName and useAuto.
% Output: results/point3/<img> (clicked) or results/point3_auto/<img> (auto).

clear; close all; clc;

%% 0. Settings
imgName = 'img1';       % image: data/<imgName>.jpg
useAuto = true;         % true = pairs of point1_auto.m, false = clicked pairs of point1.m
colors = {'r', 'b'};    % red = painting, blue = house
names = {'painting', 'house'};
outSize = 1500;         % [px] size of drawings + origin O in the rectified images (display only)

scriptDir = fileparts(which('point3'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));

im = imread(fullfile(root, 'data', [imgName, '.jpg']));
[~, p1File] = result_path(root, 'point1', imgName, useAuto);
[~, p2File] = result_path(root, 'point2', imgName, useAuto);
if ~exist(p2File, 'file'), error('Missing %s: run point2.m first', p2File); end
load(p1File, 'P', 'Q', 'l_inf');
load(p2File, 'axis1', 'axis2');
axisLines = [axis1, axis2];     % column k = axis of drawing k
Xall = [P{:}, Q{:}];            % all the points
oImg = cross(axis1, axis2);     % intersection of the axes in the image (origin O)
oImg = oImg / oImg(3);
Xview = [Xall, oImg];           % points that must be visible in the figures
[outDir, outFile, tag] = result_path(root, 'point3', imgName, useAuto);
if ~exist(outDir, 'dir'), mkdir(outDir); end
fprintf('%s, %s pairs: loaded %s and %s\n', imgName, tag, p1File, p2File);

%% 1. Affine rectification
% With l_inf = [l1 l2 1]:  H_a = [1 0 0; 0 1 0; l1 l2 1],  H_a^-T l_inf = [0 0 1].
% Parallel lines become parallel; an affinity is left, angles are still wrong.
l = l_inf / l_inf(3);
Ha = [eye(2), zeros(2, 1); l'];

lCheck = Ha' \ l_inf;           % should be [0 0 1]
lCheck = lCheck / lCheck(3);
fprintf('H_a^-T * l_inf = [%.2g  %.2g  %.2g]\n', lCheck);

% Figure 1 (scaled with a similarity, only for display)
[HaShow, RJa] = fit_to_points(Ha, Xview, outSize);
figure(1);
show_plane(im, HaShow, RJa, P, Q, axisLines, colors);
title({'Affine rectification H_a: the segments of each drawing are parallel,', ...
       'but not yet perpendicular to their axis'});
exportgraphics(gca, fullfile(outDir, '1_affine.png'));

%% 2. Metric rectification
% In the affine image C*_inf = [S 0; 0 0], S = [s11 s12; s12 s22].
% Perpendicular lines l, m:  l' C*_inf m = 0, i.e.
%   [l1*m1,  l1*m2 + l2*m1,  l2*m2] * [s11; s12; s22] = 0
% One row per pair (segment perpendicular to its axis); s = null vector of A.
A = zeros(0, 3);
for k = 1:2
    m = Ha' \ axisLines(:, k);                  % axis, affine image
    m = m / norm(m(1:2));
    for i = 1:size(P{k}, 2)
        s = Ha' \ segToLine([P{k}(1:2, i)'; Q{k}(1:2, i)']);   % segment, affine image
        s = s / norm(s(1:2));
        A(end+1, :) = [s(1)*m(1), s(1)*m(2) + s(2)*m(1), s(2)*m(2)];
    end
end
[~, ~, V] = svd(A);
s = V(:, end);
S = [s(1), s(2); s(2), s(3)];
if S(1, 1) < 0, S = -S; end                     % s is defined up to sign

% Cholesky S = Kh*Kh': the affine image is the plane seen through
% [Kh 0; 0 1], so H_m is its inverse (Kh, not K: K is the camera of point 4)
[Kh, notPD] = chol(S, 'lower');
if notPD
    error('S is not positive definite: check the pairs and the axes');
end
Hm = blkdiag(Kh \ eye(2), 1);

% Rectifying homography, scaled so that drawings + O fill about outSize px
[Hr, RJ] = fit_to_points(Hm * Ha, Xview, outSize);

% Image of C*_inf in the original image (C* -> H^-1 C* H^-T)
Cinf = Ha \ blkdiag(S, 0) / Ha';
Cinf = Cinf / norm(Cinf);

% Figure 2 (saved in section 4, with the origin O)
figure(2);
show_plane(im, Hr, RJ, P, Q, axisLines, colors);
title('Metric rectification H_r = H_m H_a: segments perpendicular to their axis, origin O (green x)');

%% 2a. What each step restores (saved in the .txt)
% spread = largest angle between a segment and the first one (0 = parallel)
% perp   = mean angle between the segments and the axis (90 = perpendicular)
steps = {'original', 'affine H_a', 'metric H_r'};
Hstep = {eye(3), Ha, Hr};
spread = zeros(3, 2);
perp = zeros(3, 2);
for t = 1:3
    for k = 1:2
        [spread(t, k), perp(t, k)] = angle_stats(Hstep{t}, P{k}, Q{k}, axisLines(:, k));
    end
end

%% 3. (i) Angle between the two symmetry axes (acute one)
axisR = Hr' \ axisLines;                        % rectified axes
theta = real(computeEuclideanAngles(axisR(:, 1), axisR(:, 2)));
theta = min(theta, 180 - theta);
fprintf('angle between the symmetry axes = %.2f deg\n', theta);

%% 4. (ii) Reference frame and coordinates of the pairs
% O = intersection of the axes, ex = direction [b; -a] of the painting
% axis, ey = ex rotated by 90 deg:  [x; y] = R (X - O),  R = [ex'; ey'].
% Units = rectified pixels (the rectification is up to scale).
O = cross(axisR(:, 1), axisR(:, 2));
O = O / O(3);
ex = [axisR(2, 1); -axisR(1, 1)];
ex = ex / norm(ex);
ey = [-ex(2); ex(1)];
R = [ex'; ey'];
Pc = cell(1, 2);
Qc = cell(1, 2);
for k = 1:2
    Pc{k} = to_frame(Hr * P{k}, O, R);
    Qc{k} = to_frame(Hr * Q{k}, O, R);
end
fprintf('origin O = (%.1f, %.1f) in the rectified image\n', O(1:2));

% Figure 2: origin O on the rectified image
figure(2);
plot(O(1), O(2), 'gx', 'MarkerSize', 14, 'LineWidth', 2.5);
exportgraphics(gca, fullfile(outDir, '2_metric.png'));

% Figure 3: coordinates of the pairs in the frame
figure(3); hold on; axis equal; grid on;
X = [Pc{:}, Qc{:}];
Lmax = 1.1 * max(vecnorm(X(1:2, :)));           % half length of the drawn axes
e2 = R * [axisR(2, 2); -axisR(1, 2)];           % house axis in the frame
e2 = e2 / norm(e2);
plot([-Lmax, Lmax], [0, 0], 'Color', colors{1}, 'LineWidth', 1.5);
plot([-Lmax, Lmax] * e2(1), [-Lmax, Lmax] * e2(2), 'Color', colors{2}, 'LineWidth', 1.5);
plot_pairs(Pc, Qc, colors);
plot(0, 0, 'gx', 'MarkerSize', 12, 'LineWidth', 2);
set(gca, 'YDir', 'reverse');                    % same orientation as the images
xlabel('x (along the painting axis)'); ylabel('y');
title({sprintf('Coordinates of the pairs (rectified pixels, up to scale), angle between the axes %.2f deg', theta), ...
       'x axis = painting axis (red), house axis (blue), origin O (green x)'});
exportgraphics(gca, fullfile(outDir, '3_coordinates.png'));

%% 5. Save the results
save(outFile, 'Ha', 'S', 'Kh', 'Hm', 'Hr', 'Cinf', ...
    'axisR', 'theta', 'O', 'R', 'Pc', 'Qc');

fid = fopen(strrep(outFile, '.mat', '.txt'), 'w');
fprintf(fid, 'Point 3 - %s, %s pairs\n\n', imgName, tag);
print_mat(fid, '1. Affine rectification H_a (x_a = H_a x):', Ha);
fprintf(fid, '   check H_a^-T * l_inf = [%.2g  %.2g  %.2g]\n\n', lCheck);
print_mat(fid, '2. Metric matrix S (C*_inf = [S 0; 0 0] in the affine image):', S);
print_mat(fid, '   Cholesky factor Kh (S = Kh*Kh''):', Kh);
print_mat(fid, '   H_m = [Kh 0; 0 1]^-1:', Hm);
print_mat(fid, sprintf('   H_r = H_m * H_a (drawings + O scaled to about %d px, x_r = H_r x):', outSize), Hr);
print_mat(fid, '   image of C*_inf in the original image (norm 1):', Cinf);
fprintf(fid, '\n   What each step restores [deg] (painting / house):\n');
fprintf(fid, '   %-11s  spread of the segments    segment-axis angle\n', '');
for t = 1:3
    fprintf(fid, '   %-11s  %7.2f / %7.2f         %7.2f / %7.2f\n', steps{t}, spread(t, :), perp(t, :));
end
fprintf(fid, '\n3. Angle between the symmetry axes = %.3f deg (or %.3f)\n\n', theta, 180 - theta);
fprintf(fid, '4. Frame: origin O = (%.2f, %.2f) in the rectified image,\n', O(1:2));
fprintf(fid, '   x axis along the painting axis, units = rectified pixels\n');
fprintf(fid, '   Coordinates P -> P'':\n');
for k = 1:2
    for i = 1:size(Pc{k}, 2)
        fprintf(fid, '   %-8s %d: (%8.2f, %8.2f) -> (%8.2f, %8.2f)\n', ...
            names{k}, i, Pc{k}(1:2, i), Qc{k}(1:2, i));
    end
end
fclose(fid);
fprintf('Results saved in %s\n', outDir);

%% Local functions

function [H, RJ] = fit_to_points(H, X, outSize)
% Scale H (similarity) so that the points X fit in about outSize pixels;
% RJ = output view around them with a 30% margin. Fitted on the drawings
% and O, not on the whole photo: its far part is stretched a lot.
Y = H * X;  Y = Y ./ Y(3, :);
sc = outSize / max(max(Y(1:2, :), [], 2) - min(Y(1:2, :), [], 2));
H = diag([sc, sc, 1]) * H;
H = H / H(3, 3);
Y = H * X;  Y = Y ./ Y(3, :);
lo = min(Y(1:2, :), [], 2);
hi = max(Y(1:2, :), [], 2);
mg = 0.3 * (hi - lo);
lo = lo - mg;  hi = hi + mg;
RJ = imref2d(round([hi(2) - lo(2), hi(1) - lo(1)]), [lo(1), hi(1)], [lo(2), hi(2)]);
end

function Xc = to_frame(X, O, R)
% Points X (3 x n) in the frame with origin O and rotation R.
X = X ./ X(3, :);
Xc = [R * (X(1:2, :) - O(1:2)); ones(1, size(X, 2))];
end

function [spread, perp] = angle_stats(H, P, Q, axisLine)
% Parallelism and perpendicularity of the segments P-P' after H.
Pm = H * P;  Pm = Pm ./ Pm(3, :);
Qm = H * Q;  Qm = Qm ./ Qm(3, :);
a = H' \ axisLine;
n = size(P, 2);
l1 = segToLine([Pm(1:2, 1)'; Qm(1:2, 1)']);         % reference segment
dev = zeros(1, n);
ang = zeros(1, n);
for i = 1:n
    li = segToLine([Pm(1:2, i)'; Qm(1:2, i)']);
    dev(i) = real(computeEuclideanAngles(li, l1));
    ang(i) = real(computeEuclideanAngles(li, a));
end
spread = max(min(dev, 180 - dev));
perp = mean(min(ang, 180 - ang));
end

function show_plane(im, H, RJ, P, Q, axisLines, colors)
% Image warped with H inside the view RJ, with segments, pairs and axes
% (points x' = H x, lines l' = H^-T l).
J = imwarp(im, projective2d(H'), 'OutputView', RJ); 
imshow(J, RJ); hold on;
Pm = cell(1, 2);
Qm = cell(1, 2);
for k = 1:2
    Pm{k} = H * P{k};  Pm{k} = Pm{k} ./ Pm{k}(3, :);
    Qm{k} = H * Q{k};  Qm{k} = Qm{k} ./ Qm{k}(3, :);
    plot([Pm{k}(1,:); Qm{k}(1,:)], [Pm{k}(2,:); Qm{k}(2,:)], '-', 'Color', colors{k}, 'LineWidth', 1);
    draw_line(H' \ axisLines(:, k), RJ.XWorldLimits, 'Color', colors{k}, 'LineWidth', 1.5);
end
plot_pairs(Pm, Qm, colors);
end

function print_mat(fid, label, M)
% Write a label and the matrix M to the file fid.
fprintf(fid, '%s\n', label);
fprintf(fid, [repmat('   %12.5e', 1, size(M, 2)), '\n'], M');
end
