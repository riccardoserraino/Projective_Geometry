function [v, ang] = vanishing_point(P, Q)
% VANISHING_POINT  Least squares common point of the lines through
% P(:,i) and Q(:,i) (lab E2c).
%
%   [v, ang] = vanishing_point(P, Q)
%
%   P, Q  3 x n homogeneous points; line i goes through P(:,i), Q(:,i)
%   v     vanishing point, divided by v(3) as in the labs
%   ang   1 x n angle [deg] between line i and the line from P(:,i) to v
%         (0 = line i passes exactly through v)
%
% The lines are the rows of L: L*v = 0 is solved in least squares, v is
% the last right singular vector of L. The points are first normalised
% with the lab function precondition.m; back to pixels with v = T \ v_n.

n = size(P, 2);
[X, T] = precondition([P, Q]);
L = cross(X(:, 1:n), X(:, n+1:end))';   % one line per row
L = L ./ vecnorm(L, 2, 2);              % same weight for every line
[~, ~, V] = svd(L);
v = T \ V(:, end);
v = v / v(3);

ang = zeros(1, n);
for i = 1:n
    ang(i) = line_angle(cross(P(:, i), Q(:, i)), cross(P(:, i), v));
end
end
