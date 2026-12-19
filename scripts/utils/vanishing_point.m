function [v, ang] = vanishing_point(P, Q)
% VANISHING_POINT  Least squares common point of the lines P(:,i)-Q(:,i).
%
%   [v, ang] = vanishing_point(P, Q)
%
%   P, Q  3 x n homogeneous points, line i goes through P(:,i) and Q(:,i)
%   v     vanishing point (v(3) = 1)
%   ang   1 x n angle [deg] between line i and the line from P(:,i) to v
%         (0 = line i passes exactly through v)
%
% Each line l_i should satisfy l_i' * v = 0: v is the last right singular
% vector of L = [l_1'; ...; l_n'], computed on normalised points.

n = size(P, 2);
[X, T] = precondition([P, Q]);
L = zeros(n, 3);
for i = 1:n
    L(i, :) = segToLine([X(1:2, i)'; X(1:2, n+i)'])';
end
[~, ~, V] = svd(L);
v = T \ V(:, end);
v = v / v(3);

ang = zeros(1, n);
for i = 1:n
    li = segToLine([P(1:2, i)'; Q(1:2, i)']);
    lv = segToLine([P(1:2, i)'; v(1:2)']);
    a = real(computeEuclideanAngles(li, lv));   % real: acosd of 1+eps
    ang(i) = min(a, 180 - a);                   % angle between lines, 0..90
end
end
