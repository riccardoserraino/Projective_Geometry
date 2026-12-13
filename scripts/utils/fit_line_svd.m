function [l, dist] = fit_line_svd(X)
% FIT_LINE_SVD  Least squares line through the points X (3 x n,
% homogeneous, third coordinate ~= 0).
%
%   [l, dist] = fit_line_svd(X)
%
%   l     line [a; b; c] with a^2 + b^2 = 1, so that |l'*x| is the
%         distance in pixels of the point x (with x(3) = 1) from the line
%   dist  1 x n distances of the points from the line [pixels]
%
% Theory: x lies on l when x'*l = 0. Stacking the points as rows we want
% X'*l = 0; with noise we take the unit l minimising ||X'*l||, i.e. the
% last right singular vector (lecture H, homogeneous least squares).
% Points normalised with precondition.m; lines go back with T'
% (if x_n = T x then l = T' l_n, so that l'*x = l_n'*x_n).

[Xn, T] = precondition(X);
[~, ~, V] = svd(Xn');
l = T' * V(:, end);
l = l / norm(l(1:2));

Xe = X ./ X(3, :);
dist = abs(l' * Xe);
end
