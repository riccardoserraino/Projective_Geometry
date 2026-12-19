%% Homework IACV 2026/27

%% Point 4: calibration matrix K of the natural camera
% Ground plane (Z = 0):  x ~ K [r1 r2 t] [X; Y; 1] = H [X; Y; 1],  H = Hr^-1 (point 3)
% The circular points I, J = [1; +-i; 0] of the plane are imaged at h1 +- i*h2
% and lie on the image of the absolute conic  omega = (K K')^-1:
%     (h1 + i h2)' omega (h1 + i h2) = 0
%     imaginary part:  h1' omega h2 = 0
%     real part:       h1' omega h1 - h2' omega h2 = 0
% Natural camera:  omega ~ [w1 0 w2; 0 w1 w3; w2 w3 w4]  (4 entries, 3 dof)
% 2 equations per image, K is the same: 4 rows A*w = 0. As for the projection
% matrix in the video (||p|| = 1) and the conics of labs E4B/E4C, w is the last
% right singular vector of A. With w1 = 1:  u0 = -w2, v0 = -w3,
% f = sqrt(w4 - u0^2 - v0^2).

clear; close all; clc;

%% 0. Settings
imgNames = {'img1', 'img2'};    % K is given in the pixel frame of img1
useAuto = true;                  % true = results of point3_auto, false = point3
rotation = 'ccw';                % how img2 is rotated into the frame of img1: 'cw' or 'ccw'
                                % (both residuals are printed as a check)

scriptDir = fileparts(which('point4'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));
outName = 'point4';
if useAuto, outName = 'point4_auto'; end     % results/point4 or results/point4_auto
outDir = fullfile(root, 'results', outName);
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 1. Plane -> image homographies H = Hr^-1 and image sizes
H = cell(1, 2);
sz = cell(1, 2);                % [height width]
for j = 1:2
    [~, p3File] = result_path(root, 'point3', imgNames{j}, useAuto);
    d = load(p3File, 'Hr');
    H{j} = inv(d.Hr);
    info = imfinfo(fullfile(root, 'data', [imgNames{j}, '.jpg']));
    sz{j} = [info.Height, info.Width];
end

%% 2. Same pixel frame for both images
% img1 is portrait, img2 landscape: one K holds only if both images use the
% same pixel frame. x1 = T * x2, T = rotation by 90 deg plus a shift. The
% direction is chosen with the setting rotation; both are solved, so the
% residuals of the two directions can be compared.
hh = sz{2}(1);  ww = sz{2}(2);
T = {[0 -1 hh+1; 1 0 0; 0 0 1], [0 1 0; -1 0 ww+1; 0 0 1]};
Tname = {'img2 rotated clockwise', 'img2 rotated counter-clockwise'};
iRot = find(strcmp(rotation, {'cw', 'ccw'}));
if isempty(iRot), error('rotation must be ''cw'' or ''ccw'''); end
if isequal(sz{1}, sz{2}), T = {eye(3)};  Tname = {'same orientation'};  iRot = 1; end

%% 3. Linear system A*w = 0 (4 equations, svd)
% The pixels are first normalised with precondition (as in the labs), on the
% corners of img1: same scale on both axes, so Kn = N*K is still natural.
wid = sz{1}(2);  hei = sz{1}(1);
[~, N] = precondition([1 wid 1 wid; 1 1 hei hei; 1 1 1 1]);
wv = cell(1, numel(T));
res = zeros(1, numel(T));
for t = 1:numel(T)
    Hn = {N * H{1}, N * T{t} * H{2}};
    A = zeros(4, 4);
    for j = 1:2
        h1 = Hn{j}(:, 1);
        h2 = Hn{j}(:, 2);
        A(2*j-1, :) = omega_row(h1, h2);                        % h1' omega h2 = 0
        A(2*j, :)   = omega_row(h1, h1) - omega_row(h2, h2);    % h1' omega h1 = h2' omega h2
    end
    A = A ./ vecnorm(A, 2, 2);                                  % same weight to every equation
    [~, S, V] = svd(A);
    wv{t} = V(:, end);                                          % ||w|| = 1
    res(t) = S(end, end);                                       % 0 = the 4 equations agree
    fprintf('%-32s residual %.3e\n', Tname{t}, res(t));
end

%% 4. K from omega
w = wv{iRot} / wv{iRot}(1);                                 % w1 = 1
u0n = -w(2);  v0n = -w(3);
f2 = w(4) - u0n^2 - v0n^2;
if f2 <= 0, error('f^2 <= 0: no valid camera, check point 3'); end
K = N \ [sqrt(f2) 0 u0n; 0 sqrt(f2) v0n; 0 0 1];            % back to pixels
K = K / K(3, 3);
f = K(1, 1);  u0 = K(1, 3);  v0 = K(2, 3);
pp2 = T{iRot} \ [u0; v0; 1];                                % principal point in img2
Kimg = {K, [f 0 pp2(1); 0 f pp2(2); 0 0 1]};                % K in the frame of each image
fprintf('Used: %s\nf = %.1f px, u0 = %.1f px, v0 = %.1f px (frame of img1)\n', Tname{iRot}, f, u0, v0);
disp(K);

%% 5. Check: r1 = K^-1 h1 and r2 = K^-1 h2 orthogonal and of equal length
angR = zeros(1, 2);
ratioR = zeros(1, 2);
Hc = {H{1}, T{iRot} * H{2}};
for j = 1:2
    r1 = K \ Hc{j}(:, 1);
    r2 = K \ Hc{j}(:, 2);
    angR(j) = acosd(abs(r1' * r2) / (norm(r1) * norm(r2)));
    ratioR(j) = norm(r1) / norm(r2);
    fprintf('%s: angle(r1, r2) = %.2f deg (90), |r1|/|r2| = %.3f (1)\n', imgNames{j}, angR(j), ratioR(j));
end

%% 6. Save the results: results/point4(_auto)/point4(_auto)_<rotation>_results
% (Kimg{j} = K in the pixel frame of image j, for point 5)
save(fullfile(outDir, [outName, '_', rotation, '_results.mat']), 'K', 'Kimg', 'f', 'u0', 'v0', 'res', 'angR', 'ratioR');
fid = fopen(fullfile(outDir, [outName, '_', rotation, '_results.txt']), 'w');
fprintf(fid, 'Point 4 - calibration of the natural camera (useAuto = %d)\n\n', useAuto);
for t = 1:numel(T)
    fprintf(fid, '%-32s residual %.3e\n', Tname{t}, res(t));
end
fprintf(fid, 'used: %s\n\nf = %.2f px, u0 = %.2f px, v0 = %.2f px (frame of img1)\n\n', Tname{iRot}, f, u0, v0);
for j = 1:2
    fprintf(fid, 'K of %s =\n', imgNames{j});
    fprintf(fid, '   %10.2f %10.2f %10.2f\n', Kimg{j}');
    fprintf(fid, '   check: angle(r1, r2) = %.2f deg, |r1|/|r2| = %.3f\n', angR(j), ratioR(j));
end
fclose(fid);
fprintf('Results saved in %s\n', outDir);

%% Local function

function row = omega_row(p, q)
% p' omega q = row * [w1; w2; w3; w4],  omega = [w1 0 w2; 0 w1 w3; w2 w3 w4]
row = [p(1)*q(1) + p(2)*q(2), p(1)*q(3) + p(3)*q(1), p(2)*q(3) + p(3)*q(2), p(3)*q(3)];
end
