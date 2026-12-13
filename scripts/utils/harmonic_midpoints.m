function M = harmonic_midpoints(P, Q, v)
% HARMONIC_MIDPOINTS  Images of the midpoints of the segments P(:,i) Q(:,i).
%
%   M = harmonic_midpoints(P, Q, v)
%
%   P, Q  3 x n homogeneous points (symmetric pairs)
%   v     vanishing point of the direction of the segments
%   M     3 x n images of the midpoints (third coordinate = 1)
%
% Theory (lecture E, appendix 5): on the plane, the midpoint M and the
% point at infinity of the segment are harmonic conjugates with respect
% to P and P': CR(P, P'; M, inf) = -1. The cross ratio is invariant under
% the projection, so in the image CR(p, p'; m, v) = -1.
% If v = a*p + b*p', its harmonic conjugate is m = a*p - b*p'.
% v is not exactly on the line pp' (click errors): a, b by least squares.

n = size(P, 2);
M = zeros(3, n);
for i = 1:n
    p = P(:, i);
    q = Q(:, i);
    ab = [p, q] \ v;            % v ~ a*p + b*q
    m = ab(1) * p - ab(2) * q;
    M(:, i) = m / m(3);
end
end
