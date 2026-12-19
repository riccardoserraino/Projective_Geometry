function M = harmonic_midpoints(P, Q, v)
% HARMONIC_MIDPOINTS  Images of the midpoints of the segments P(:,i)-Q(:,i).
%
%   M = harmonic_midpoints(P, Q, v)
%
%   P, Q  3 x n symmetric pairs
%   v     vanishing point of the direction of the segments
%   M     3 x n images of the midpoints (third coordinate = 1)
%
% On the plane CR(P, P'; M, inf) = -1, and the cross ratio is kept by the
% projection: CR(p, p'; m, v) = -1. If v = a*p + b*p', then m = a*p - b*p'.
% v is not exactly on the line p-p', so a, b come from least squares: the
% points are normalised first, otherwise the pixel coordinates (~1000)
% outweigh the third coordinate (1) and m is biased.

n = size(P, 2);
[X, T] = precondition([P, Q]);
v = T * v;
M = zeros(3, n);
for i = 1:n
    p = X(:, i);
    q = X(:, n + i);
    ab = [p, q] \ v;
    M(:, i) = ab(1) * p - ab(2) * q;
end
M = T \ M;
M = M ./ M(3, :);
end
