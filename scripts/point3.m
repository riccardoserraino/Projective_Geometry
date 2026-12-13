%% Homework IACV 2026/27

%% Point 3: Euclidean rectification of the ground plane
% Stratified rectification, as in labs E4A and E4C:
%  1. affine step H_a: the vanishing line l_inf (point 1) goes back to the
%     line at infinity [0 0 1]      -> parallelism is restored;
%  2. metric step H_m: every segment P-P' is perpendicular to the axis of
%     its drawing (point 2). These right angles give the dual conic to the
%     circular points C*_inf, and from it H_m  -> angles are restored.
%  H_r = H_m * H_a maps the image onto the ground plane up to a similarity.
% On the rectified plane: (i) angle between the two symmetry axes,
% (ii) coordinates of the pairs in a frame with the origin at the
% intersection of the axes and the x axis along the painting axis.
% Uses the results of point1.m and point2.m (run them first).
% Functions are in scripts/utils (lab functions: segToLine,
% computeEuclideanAngles). Local functions (end of file): display
% scaling, change of frame, angle statistics, plotting and printing.
% Figures and numerical results are saved in results/point3/<imgName>.

clear; close all; clc;

%% 0. Settings and Initialization
imgName = 'img1';       % image to process: data/<imgName>.jpg
colors = {'r', 'b'};    % red = painting, blue = house
names = {'painting', 'house'};
outSize = 1500;         % size of the drawings in the rectified images [pixels] (only for display)

% Project folder = parent of the "scripts" folder that contains this file
scriptDir = fileparts(which('point3'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));

im = imread(fullfile(root, 'data', [imgName, '.jpg']));
load(fullfile(root, 'results', 'point1', imgName, 'point1_results.mat'), 'P', 'Q', 'l_inf');
load(fullfile(root, 'results', 'point2', imgName, 'point2_results.mat'), 'axis1', 'axis2');
axisLines = [axis1, axis2];     % column k = image of the symmetry axis of drawing k
Xall = [P{:}, Q{:}];            % all the symmetric points (for the display scaling)
outDir = fullfile(root, 'results', 'point3', imgName);
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Affine rectification (lab E4A)
% With l_inf = [l1 l2 l3] scaled so that l3 = 1:
%         [ 1  0  0 ]
%   H_a = [ 0  1  0 ]       lines map as l' = H_a^-T l,  H_a^-T l_inf = [0 0 1]
%         [ l1 l2 1 ]
% After H_a parallel lines of the ground plane are parallel in the image;
% an unknown affinity is left, so angles are still wrong.
l = l_inf / l_inf(3);
Ha = [eye(2), zeros(2, 1); l'];

lCheck = Ha' \ l_inf;           % should be [0 0 1] (up to scale)
lCheck = lCheck / lCheck(3);
fprintf('H_a^-T * l_inf = [%.2g  %.2g  %.2g]\n', lCheck);

% Figure 1: affine rectified image, only around the drawings. The scaling
% (fit_to_points) is a similarity, only to get a reasonable image size.
[HaShow, RJa] = fit_to_points(Ha, Xall, outSize);
figure(1);
show_plane(im, HaShow, RJa, P, Q, axisLines, colors);
title('Affine rectification H_a: segments P-P'' parallel, angles not yet');
exportgraphics(gca, fullfile(outDir, '1_affine.png'));

%% 2. Metric rectification (lab E4C, with Cholesky)
% In the affine image the dual conic to the circular points is
%   C*_inf = [S 0; 0 0],   S = [s11 s12; s12 s22]  (metric matrix, 2 dof)
% Two perpendicular lines l, m satisfy l' * C*_inf * m = 0, i.e.
%   [l1*m1,  l1*m2 + l2*m1,  l2*m2] * [s11; s12; s22] = 0
% Lines in the affine image: l' = H_a^-T l. Every segment P-P' is
% perpendicular to the axis of its drawing: one row per pair (12 rows),
% two different directions (two drawings) -> s = null vector of A (svd).
A = zeros(0, 3);
for k = 1:2
    m = Ha' \ axisLines(:, k);                  % axis in the affine image
    m = m / norm(m(1:2));
    for i = 1:size(P{k}, 2)
        s = Ha' \ segToLine([P{k}(1:2, i)'; Q{k}(1:2, i)']);   % segment in the affine image
        s = s / norm(s(1:2));
        A(end+1, :) = [s(1)*m(1), s(1)*m(2) + s(2)*m(1), s(2)*m(2)];
    end
end
[~, ~, V] = svd(A);
s = V(:, end);
S = [s(1), s(2); s(2), s(3)];
if S(1, 1) < 0, S = -S; end                     % s is defined up to sign

% Cholesky: S = Kh*Kh' (Kh lower triangular). The affine image is the plane
% seen through the affinity H_s = [Kh 0; 0 1], so H_m = H_s^-1.
% (Kh, not K: K is the calibration matrix of point 4.)
[Kh, notPD] = chol(S, 'lower');
if notPD
    error('S is not positive definite: check the pairs and the axes');
end
Hm = blkdiag(Kh \ eye(2), 1);

% Rectifying homography, scaled (similarity) so that the drawings fill
% about outSize pixels; RJ = output view around the drawings
[Hr, RJ] = fit_to_points(Hm * Ha, Xall, outSize);

% Image of C*_inf in the original image (C transforms as H^-1 C H^-T),
% useful for the calibration in point 4
Cinf = Ha \ blkdiag(S, 0) / Ha';
Cinf = Cinf / norm(Cinf);

% Figure 2: metric rectified image (saved in section 4, after adding the
% origin O of the frame)
figure(2);
show_plane(im, Hr, RJ, P, Q, axisLines, colors);
title('Metric rectification H_r = H_m H_a: segments perpendicular to the axes, origin O (x)');

%% 2a. What each step restores (for the report; saved in the .txt)
% For each drawing, after no rectification / H_a / H_r:
%   spread = largest angle between a segment P-P' and the first one (0 = parallel)
%   perp   = mean angle between the segments and the axis       (90 = perpendicular)
steps = {'original', 'affine H_a', 'metric H_r'};
Hstep = {eye(3), Ha, Hr};
spread = zeros(3, 2);
perp = zeros(3, 2);
for t = 1:3
    for k = 1:2
        [spread(t, k), perp(t, k)] = angle_stats(Hstep{t}, P{k}, Q{k}, axisLines(:, k));
    end
end

%% 3. (i) Angle between the two symmetry axes
% Rectified axes: a_k' = H_r^-T a_k. Lines are not oriented: the angle is
% theta or 180 - theta, the acute one is reported.
axisR = Hr' \ axisLines;
theta = real(computeEuclideanAngles(axisR(:, 1), axisR(:, 2)));   % lab function, 0..180
theta = min(theta, 180 - theta);
fprintf('angle between the symmetry axes = %.2f deg\n', theta);

%% 4. (ii) Reference frame and coordinates of the pairs
% Origin O = a1' x a2' (intersection of the rectified axes).
% x axis along the painting axis: unit direction ex = [b; -a] of a1' = [a b c],
% y axis ey = ex rotated by 90 deg. Coordinates of a rectified point X:
%   [x; y] = R * (X - O),   R = [ex'; ey']   (a rotation)
% Units = rectified pixels: the rectification is only up to scale.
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

% Figure 2 (completed): origin O on the rectified image
figure(2);
plot(O(1), O(2), 'gx', 'MarkerSize', 14, 'LineWidth', 2.5);
exportgraphics(gca, fullfile(outDir, '2_metric.png'));

% Figure 3: coordinates of the pairs in the frame (the origin O is the
% green x, the x axis is the painting axis)
figure(3); hold on; axis equal; grid on;
X = [Pc{:}, Qc{:}];
Lmax = 1.1 * max(vecnorm(X(1:2, :)));           % half length of the drawn axes
e2 = R * [axisR(2, 2); -axisR(1, 2)];           % direction of the house axis in the frame
e2 = e2 / norm(e2);
plot([-Lmax, Lmax], [0, 0], 'Color', colors{1}, 'LineWidth', 1.5);
plot([-Lmax, Lmax] * e2(1), [-Lmax, Lmax] * e2(2), 'Color', colors{2}, 'LineWidth', 1.5);
plot_pairs(Pc, Qc, colors);
plot(0, 0, 'gx', 'MarkerSize', 12, 'LineWidth', 2);
set(gca, 'YDir', 'reverse');                    % same orientation as the images
xlabel('x (along the painting axis)'); ylabel('y');
title(sprintf('Coordinates of the pairs (rectified pixels), angle between the axes %.2f deg', theta));
exportgraphics(gca, fullfile(outDir, '3_coordinates.png'));

%% 5. Save the numerical results
save(fullfile(outDir, 'point3_results.mat'), 'Ha', 'S', 'Kh', 'Hm', 'Hr', 'Cinf', ...
    'axisR', 'theta', 'O', 'R', 'Pc', 'Qc');

fid = fopen(fullfile(outDir, 'point3_results.txt'), 'w');
fprintf(fid, 'Point 3 - %s\n\n', imgName);
print_mat(fid, '1. Affine rectification H_a (x_a = H_a x):', Ha);
fprintf(fid, '   check H_a^-T * l_inf = [%.2g  %.2g  %.2g]\n\n', lCheck);
print_mat(fid, '2. Metric matrix S (C*_inf = [S 0; 0 0] in the affine image):', S);
print_mat(fid, '   Cholesky factor Kh (S = Kh*Kh''):', Kh);
print_mat(fid, '   H_m = [Kh 0; 0 1]^-1:', Hm);
print_mat(fid, sprintf('   H_r = H_m * H_a (drawings scaled to about %d px, x_r = H_r x):', outSize), Hr);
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
% Scale H (a similarity, angles and ratios unchanged) so that the points X
% (3 x n) are mapped into a box of about outSize pixels, and return the
% output view RJ (imref2d) around them, with a margin of 30% on each side.
% Fitting on the drawings, not on the image corners: the far part of the
% photo is stretched a lot by the rectification and would make the
% drawings tiny.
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
% Points X (3 x n, homogeneous) in the frame with origin O and rotation R.
X = X ./ X(3, :);
Xc = [R * (X(1:2, :) - O(1:2)); ones(1, size(X, 2))];
end

function [spread, perp] = angle_stats(H, P, Q, axisLine)
% Parallelism and perpendicularity of the segments P-P' after H.
% Lines with the lab segToLine, angles with the lab computeEuclideanAngles.
Pm = H * P;  Pm = Pm ./ Pm(3, :);
Qm = H * Q;  Qm = Qm ./ Qm(3, :);
a = H' \ axisLine;
n = size(P, 2);
l1 = segToLine([Pm(1:2, 1)'; Qm(1:2, 1)']);         % first segment = reference
dev = zeros(1, n);
ang = zeros(1, n);
for i = 1:n
    li = segToLine([Pm(1:2, i)'; Qm(1:2, i)']);
    dev(i) = real(computeEuclideanAngles(li, l1));  % real: acosd of 1+eps
    ang(i) = real(computeEuclideanAngles(li, a));
end
spread = max(min(dev, 180 - dev));                  % largest deviation from segment 1
perp = mean(min(ang, 180 - ang));
end

function show_plane(im, H, RJ, P, Q, axisLines, colors)
% Image warped with H (imwarp as in the labs), only inside the output
% view RJ, with the segments P-P', the pairs and the axes mapped by H
% (points x' = H x, lines l' = H^-T l).
% to warp everything the code should be changed to fittosize and not
% fittopoints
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
% Write a label and the matrix M (one row per line) to the file fid.
fprintf(fid, '%s\n', label);
fprintf(fid, [repmat('   %12.5e', 1, size(M, 2)), '\n'], M');
end
