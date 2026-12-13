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
L = zeros(n, 3);                        % one line per row
for i = 1:n
    % lab function: line through two points, already normalised
    % (same weight for every line)
    L(i, :) = segToLine([X(1:2, i)'; X(1:2, n+i)'])';
end
[~, ~, V] = svd(L);
v = T \ V(:, end);
v = v / v(3);

ang = zeros(1, n);
for i = 1:n
    li = segToLine([P(1:2, i)'; Q(1:2, i)']);    % line i
    lv = segToLine([P(1:2, i)'; v(1:2)']);       % line from P(:,i) to v
    % lab function, 0..180 deg; real() because acosd of 1+eps is complex,
    % min() because the angle between two lines is at most 90 deg
    a = real(computeEuclideanAngles(li, lv));
    ang(i) = min(a, 180 - a);
end
end
