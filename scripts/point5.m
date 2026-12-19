%% Homework IACV 2026/27

%% Point 5: position of the ground plane with respect to the camera
% Ground plane (z_w = 0), world frame of point 3 (origin O, x along the painting axis):
%     x ~ K [r1 r2 t] [x_w; y_w; 1] = Hp [x_w; y_w; 1]
% Point 3 gives Hp (plane -> image) and point 4 gives K, so
%     K^-1 Hp = lambda [r1 r2 t],   |r1| = |r2| = 1  (fixes lambda)
%     r3 = r1 x r2,   R = [r1 r2 r3]  made exactly orthogonal with the svd
% Position of the plane with respect to the camera (x_c = R x_w + t):
%     camera centre   c_w = -R' t   (in the frame of the plane)
%     normal of pi    n   = -R(:,3) (in the camera frame, pointing to the camera)
%     distance        d   = R(:,3)' t,   so  pi: n'X + d = 0
%     angle between the optical axis and the normal:  cos(gamma) = |R(3,3)|
% Lengths are in rectified pixels (point 3 is known up to scale): image 1 and
% image 2 have each their own unit. R and gamma do not depend on the scale.
% Input: point 1 (P, Q), point 3 (Hr, O, R), point 4 (K of each image).
% Output: results/point5/<img> (clicked) or results/point5_auto/<img> (auto).

clear; close all; clc;

%% 0. Settings
imgNames = {'img1', 'img2'};
useAuto = false;        % same as point4.m: true = SIFT + RANSAC pairs, false = clicked pairs
rotation = 'ccw';       % rotation chosen in point4.m ('cw' or 'ccw')
colors = {'r', 'b'};    % red = painting, blue = house
gridStep = 250;         % [rectified px] spacing of the grid drawn on the plane (display only)

scriptDir = fileparts(which('point5'));
root = fileparts(scriptDir);
addpath(fullfile(scriptDir, 'utils'));

% K of point 4: Kimg{j} = K written in the pixel frame of image j
outName4 = 'point4';
if useAuto, outName4 = 'point4_auto'; end
k4File = fullfile(root, 'results', outName4, [outName4, '_', rotation, '_results.mat']);
if ~exist(k4File, 'file')
    error('Missing %s: run point4.m with the same useAuto and rotation', k4File);
end
load(k4File, 'Kimg');

for j = 1:2
    imgName = imgNames{j};
    K = Kimg{j};
    im = imread(fullfile(root, 'data', [imgName, '.jpg']));
    [hei, wid, ~] = size(im);
    [~, p1File] = result_path(root, 'point1', imgName, useAuto);
    [~, p3File] = result_path(root, 'point3', imgName, useAuto);
    [outDir, outFile, tag] = result_path(root, 'point5', imgName, useAuto);
    if ~exist(outDir, 'dir'), mkdir(outDir); end
    load(p1File, 'P', 'Q');                                  % pairs in the image
    p3 = load(p3File, 'Hr', 'R', 'O', 'Pc', 'Qc', 'axisR');  % rectification and frame of point 3
    fprintf('\n===== %s, %s pairs =====\n', imgName, tag);

    %% 1. Homography Hp from the plane (frame of point 3) to the image
    % The frame of point 3 is [x; y] = Rf (x_r - O), x_r = rectified pixels.
    Rf = p3.R;
    F = [Rf, -Rf * p3.O(1:2); 0 0 1];                        % rectified pixels -> plane frame
    Hp = inv(F * p3.Hr);                                     % plane frame -> image

    %% 2. Pose of the plane: [r1 r2 t] from K^-1 Hp
    M = K \ Hp;
    lambda = 1 / mean(vecnorm(M(:, 1:2)));                   % |r1| = |r2| = 1 (mean of the two norms)
    M = lambda * M;
    if M(3, 3) < 0, M = -M; end                              % the plane is in front of the camera: t_z > 0
    r1 = M(:, 1);  r2 = M(:, 2);  t = M(:, 3);
    r3 = cross(r1, r2);                                      % the third column is the cross product
    [U, S, V] = svd([r1, r2, r3]);                           % noise: [r1 r2 r3] is not exactly a rotation
    R = U * V';                                              % closest rotation matrix
    sv = diag(S)';                                           % all 1 if the data were exact

    %% 3. Position of the plane with respect to the camera
    c = -R' * t;                                             % camera centre in the frame of the plane
    n = -R(:, 3);                                            % unit normal of pi in the camera frame
    d = R(:, 3)' * t;                                        % distance camera - plane
    piCam = [n; d];                                          % pi in the camera frame: n'X + d = 0
    gam = acosd(abs(R(3, 3)));                               % optical axis - normal angle
    if d < 0
        warning('%s: camera below the plane, the rectified image of point 3 is mirrored', imgName);
    end

    %% 4. Check: reproject the pairs with K, R, t and compare with the image points
    Hq = K * [R(:, 1:2), t];
    Pr = cell(1, 2);
    Qr = cell(1, 2);
    err = [];
    for k = 1:2
        Pr{k} = Hq * p3.Pc{k};  Pr{k} = Pr{k} ./ Pr{k}(3, :);
        Qr{k} = Hq * p3.Qc{k};  Qr{k} = Qr{k} ./ Qr{k}(3, :);
        err = [err, vecnorm(Pr{k}(1:2, :) - P{k}(1:2, :) ./ P{k}(3, :)), ...
                    vecnorm(Qr{k}(1:2, :) - Q{k}(1:2, :) ./ Q{k}(3, :))];
    end

    %% 5. Log
    s = struct('img', imgName, 'tag', tag, 'K', K, 'lambda', lambda, 'sv', sv, 'R', R, 't', t, ...
               'c', c, 'n', n, 'd', d, 'gam', gam, 'err', err);
    print_pose(1, s);

    %% 6. Figures
    % Figure: the plane drawn on the photo (grid, axes, reprojected points)
    figure(2*j - 1);
    show_reprojection(im, P, Q, Pr, Qr, Hq, p3.Pc, p3.Qc, p3.R, p3.axisR, colors, gridStep);
    title(sprintf('%s: plane \\pi reprojected with K, R, t (rms error %.1f px)', imgName, sqrt(mean(err.^2))));
    exportgraphics(gca, fullfile(outDir, '1_reprojection.png'));

    % Figure: camera and ground plane in 3D (rotate it with the mouse)
    e2 = p3.R * [p3.axisR(2, 2); -p3.axisR(1, 2)];           % house axis in the frame of point 3
    e2 = e2 / norm(e2);
    figure(2*j);
    set(gcf, 'Position', [100 100 1000 800]);
    show_scene(p3.Pc, p3.Qc, e2, R, t, K, wid, hei, d, colors);
    % View: seen from the side, the camera looks towards the right of the figure,
    % so its height and its tilt over the plane are well visible (rotate it with the mouse)
    a = diag([1 -1 -1]) * R' * [0; 0; 1];                    % optical axis in the display frame
    view(atan2d(a(2), a(1)) + 30, 22);
    rotate3d on;
    title({sprintf('%s: camera and ground plane \\pi', imgName), ...
           sprintf('d = %.0f, \\gamma = %.1f deg (lengths in rectified pixels of %s)', d, gam, imgName)});
    exportgraphics(gca, fullfile(outDir, '2_camera_3d.png'));

    %% 7. Save the results
    save(outFile, 'K', 'Hp', 'lambda', 'sv', 'R', 't', 'c', 'n', 'd', 'piCam', 'gam', 'err');
    fid = fopen(strrep(outFile, '.mat', '.txt'), 'w');
    fprintf(fid, 'Point 5 - %s, %s pairs, K of point 4 (%s)\n', imgName, tag, rotation);
    print_pose(fid, s);
    fclose(fid);
    fprintf('Results saved in %s\n', outDir);
end

%% Local functions

function print_pose(fid, s)
% Write the pose of the plane (see the theory at the top) to the file fid (1 = screen).
fprintf(fid, '\nK = [%.1f 0 %.1f; 0 %.1f %.1f; 0 0 1]\n', s.K(1,1), s.K(1,3), s.K(2,2), s.K(2,3));
fprintf(fid, 'lambda = %.4g (|r1| = |r2| = 1)\n', s.lambda);
fprintf(fid, 'singular values of [r1 r2 r3] = %.4f %.4f %.4f (1 = exact rotation)\n', s.sv);
fprintf(fid, '\nR (world -> camera) =\n');
fprintf(fid, '   %9.4f %9.4f %9.4f\n', s.R');
fprintf(fid, 't = [%.1f  %.1f  %.1f]\n', s.t);
fprintf(fid, '\nCamera centre in the frame of the plane c_w = [%.1f  %.1f  %.1f]\n', s.c);
fprintf(fid, 'Plane pi in the camera frame: n''X + d = 0, unit normal n = [%.4f  %.4f  %.4f] (towards the camera)\n', s.n);
fprintf(fid, 'Distance camera - plane d = %.1f rectified px\n', s.d);
fprintf(fid, 'Height / horizontal distance of the camera from O = %.3f (no unit, can be compared)\n', s.d / norm(s.c(1:2)));
fprintf(fid, 'Angle optical axis - normal gamma = %.2f deg (camera looks down by %.2f deg)\n', s.gam, 90 - s.gam);
fprintf(fid, 'Reprojection of the %d points: rms %.2f px, max %.2f px\n', numel(s.err), sqrt(mean(s.err.^2)), max(s.err));
end

function show_reprojection(im, P, Q, Pr, Qr, Hq, Pc, Qc, Rf, axisR, colors, gridStep)
% Photo with the plane drawn on it: grid, symmetry axes, measured and reprojected pairs.
imshow(im); hold on;
[hei, wid, ~] = size(im);
X = [Pc{:}, Qc{:}];
lo = gridStep * floor(min(X(1:2, :), [], 2) / gridStep) - gridStep;
hi = gridStep * ceil(max(X(1:2, :), [], 2) / gridStep) + gridStep;
for x = lo(1):gridStep:hi(1)                                % grid lines of the plane (straight in the image)
    draw_plane_line(Hq, [x; lo(2)], [x; hi(2)], [0.6 0.9 1], 0.8);
end
for y = lo(2):gridStep:hi(2)
    draw_plane_line(Hq, [lo(1); y], [hi(1); y], [0.6 0.9 1], 0.8);
end
L = max(abs([lo; hi])) * 1.5;                               % symmetry axes in the plane frame
e2 = Rf * [axisR(2, 2); -axisR(1, 2)];
e2 = e2 / norm(e2);
draw_plane_line(Hq, [-L; 0], [L; 0], colors{1}, 2);          % painting axis = x axis
draw_plane_line(Hq, -L * e2, L * e2, colors{2}, 2);          % house axis
o = Hq * [0; 0; 1];
plot(o(1) / o(3), o(2) / o(3), 'gx', 'MarkerSize', 14, 'LineWidth', 2.5);   % origin O
plot_pairs(P, Q, colors, 'x');                              % measured points
for k = 1:2                                                 % reprojected points
    plot([Pr{k}(1, :), Qr{k}(1, :)], [Pr{k}(2, :), Qr{k}(2, :)], 'o', ...
        'Color', 'g', 'MarkerSize', 9, 'LineWidth', 1.2);
end
xlim([0.5, wid + 0.5]);  ylim([0.5, hei + 0.5]);            % keep the photo size
end

function draw_plane_line(Hq, a, b, color, width)
% Segment from a to b (2 x 1 points of the plane) drawn in the image.
% Points behind the camera (depth <= 0, beyond the horizon) are not drawn.
u = linspace(0, 1, 200);
X = Hq * [a + (b - a) * u; ones(1, 200)];
X(:, X(3, :) <= 0) = NaN;
plot(X(1, :) ./ X(3, :), X(2, :) ./ X(3, :), '-', 'Color', color, 'LineWidth', width);
end

function show_scene(Pc, Qc, e2, R, t, K, wid, hei, d, colors)
% Ground plane and camera in 3D. Display frame (x, -y, -z) of the plane frame:
% z points up and the top view looks like the rectified image of point 3.
D = diag([1 -1 -1]);
hold on; axis equal; grid on; box on;
X = [Pc{:}, Qc{:}];
L = 1.1 * max(vecnorm(X(1:2, :)));                          % half size of the drawn plane
fill3([-L L L -L], [-L -L L L], zeros(1, 4), [0.9 0.9 0.9], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
plot3([-L L], [0 0], [0 0], 'Color', colors{1}, 'LineWidth', 1.5);              % painting axis
plot3([-L L] * e2(1), -[-L L] * e2(2), [0 0], 'Color', colors{2}, 'LineWidth', 1.5);   % house axis
for k = 1:2                                                 % symmetric pairs: segment P - P'
    plot3([Pc{k}(1, :); Qc{k}(1, :)], -[Pc{k}(2, :); Qc{k}(2, :)], zeros(2, size(Pc{k}, 2)), '-', ...
        'Color', colors{k}, 'LineWidth', 0.8);
    plot3([Pc{k}(1, :), Qc{k}(1, :)], -[Pc{k}(2, :), Qc{k}(2, :)], zeros(1, 2 * size(Pc{k}, 2)), 'o', ...
        'Color', colors{k}, 'MarkerFaceColor', colors{k}, 'MarkerSize', 4);
end
plot3(0, 0, 0, 'gx', 'MarkerSize', 12, 'LineWidth', 2.5);   % origin O
a = 0.3 * L;                                                % axes of the plane frame
plot3([0 a], [0 0], [0 0], 'k', 'LineWidth', 2);   text(a, 0, 0, ' x', 'FontWeight', 'bold');
plot3([0 0], [0 -a], [0 0], 'k', 'LineWidth', 2);  text(0, -a, 0, ' y', 'FontWeight', 'bold');
plot3([0 0], [0 0], [0 a], 'k', 'LineWidth', 2);   text(0, 0, a, ' z', 'FontWeight', 'bold');

% Camera: centre, image plane (4 corners at depth s) and optical axis
C = D * (-R' * t);                                          % camera centre
s = 0.4 * d;
Xc = s * (K \ [0 wid wid 0; 0 0 hei hei; 1 1 1 1]);           % corners of the image, camera frame
Xw = D * (R' * (Xc - t));                                   % same corners in the display frame
for i = 1:4
    plot3([C(1) Xw(1, i)], [C(2) Xw(2, i)], [C(3) Xw(3, i)], 'k-');
end
plot3(Xw(1, [1:4 1]), Xw(2, [1:4 1]), Xw(3, [1:4 1]), 'k-', 'LineWidth', 1.5);
ax = D * (R' * ([0; 0; 1.5 * s] - t));                      % optical axis
plot3([C(1) ax(1)], [C(2) ax(2)], [C(3) ax(3)], 'm-', 'LineWidth', 1.5);
plot3(C(1), C(2), C(3), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
plot3([C(1) C(1)], [C(2) C(2)], [0 C(3)], 'k:');           % distance to the plane
text(C(1), C(2), C(3) / 4, sprintf(' d = %.0f', d));
xlabel('x (painting axis)'); ylabel('-y'); zlabel('height above \pi');
end
