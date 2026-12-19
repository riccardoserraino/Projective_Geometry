function [in, e] = ransac_symmetry(P, Q, thr, nIter, minDist)
% RANSAC_SYMMETRY  Pairs of one symmetric drawing, chosen with the image
% of the reflection about its axis (harmonic homology).
%
%   [in, e] = ransac_symmetry(P, Q, thr, nIter, minDist)
%
%   P, Q     3 x n candidate pairs (third coordinate = 1)
%   thr      [px] inlier threshold on the transfer error
%   nIter    number of random samples
%   minDist  [px] minimum distance between the two pairs of a sample
%   in       1 x n logical, true for the inliers
%   e        1 x n transfer error of each pair [px]
%
% In the image the reflection becomes
%   W = I - 2 * v*a' / (a'*v),      W*p = p'  and  W*p' = p
% v = vanishing point of the segments P-P', a = image of the axis.
% Two pairs fix W: v = intersection of their segments, a = line through
% the images of their midpoints. Transfer error of a pair:
%   e = (|W p - p'| + |W p' - p|) / 2
% it checks both the direction of P-P' and the position of P' along it.
% The best W (MSAC cost) is refitted on all its inliers, then the inliers
% are computed again.

n = size(P, 2);
bestCost = inf;
in = false(1, n);
for it = 1:nIter
    s = randperm(n, 2);
    if norm(P(1:2, s(1)) - P(1:2, s(2))) < minDist, continue; end
    v = cross(cross(P(:, s(1)), Q(:, s(1))), cross(P(:, s(2)), Q(:, s(2))));
    a = cross_midpoints(P(:, s), Q(:, s), v);
    W = homology(v, a);
    if isempty(W), continue; end

    e = transfer_error(W, P, Q);
    cost = sum(min(e, thr).^2);
    if cost < bestCost
        bestCost = cost;
        in = e < thr;
    end
end

% refit on all the inliers
if sum(in) < 2
    error('ransac_symmetry: no valid sample, lower minDist or raise thr');
end
v = vanishing_point(P(:, in), Q(:, in));
a = fit_line(harmonic_midpoints(P(:, in), Q(:, in), v));
e = transfer_error(homology(v, a), P, Q);
in = e < thr;
end

function a = cross_midpoints(P, Q, v)
% Line through the images of the midpoints of two pairs.
M = harmonic_midpoints(P, Q, v);
a = cross(M(:, 1), M(:, 2));
end

function W = homology(v, a)
% Harmonic homology with vertex v and axis a (empty if v is on a).
if abs(a' * v) < 1e-9 * norm(a) * norm(v)
    W = [];
else
    W = eye(3) - 2 * (v * a') / (a' * v);
end
end

function e = transfer_error(W, P, Q)
% Mean of |W p - p'| and |W p' - p| for each pair [px].
e = (dist(W * P, Q) + dist(W * Q, P)) / 2;
end

function d = dist(X, Y)
% Distance between homogeneous points.
d = vecnorm(X(1:2, :) ./ X(3, :) - Y(1:2, :) ./ Y(3, :));
end
