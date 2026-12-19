function [X, idx] = axis_points_from_pairs(P, Q, center, maxDist, minPairDist)
% AXIS_POINTS_FROM_PAIRS  Points of the image of the symmetry axis, from
% intersections of symmetric lines (the vanishing point is not used).
%
%   [X, idx] = axis_points_from_pairs(P, Q, center, maxDist, minPairDist)
%
%   P, Q         3 x n symmetric pairs
%   center       [x; y] centre of the image
%   maxDist      [px] points farther than this from the centre are discarded
%   minPairDist  [px] pairs i, j are used only if P_i and P_j are at least
%                this far apart (short lines have a noisy direction)
%   X            3 x m points of the axis (third coordinate = 1)
%   idx          3 x m, column [i; j; t]: X(:,c) comes from pairs i, j,
%                t = 1 for P_i P_j with P'_i P'_j, t = 2 for P_i P'_j with P'_i P_j
%
% The reflection maps line P_i P_j onto P'_i P'_j, so they meet on the axis;
% the same for P_i P'_j and P'_i P_j. Incidence is kept by the projection.

n = size(P, 2);
X = zeros(3, 0);
idx = zeros(3, 0);
D = squareform(pdist(P(1:2, :)'));
for i = 1:n-1
    for j = i+1:n
        if D(i, j) < minPairDist, continue; end
        L = {segToLine([P(1:2,i)'; P(1:2,j)']), segToLine([Q(1:2,i)'; Q(1:2,j)']); ...
             segToLine([P(1:2,i)'; Q(1:2,j)']), segToLine([Q(1:2,i)'; P(1:2,j)'])};
        for t = 1:2
            x = cross(L{t, 1}, L{t, 2});
            if abs(x(3)) < 1e-12 * norm(x), continue; end   % parallel lines
            x = x / x(3);
            if norm(x(1:2) - center(:)) >= maxDist, continue; end
            X(:, end+1) = x;                %#ok<AGROW>
            idx(:, end+1) = [i; j; t];      %#ok<AGROW>
        end
    end
end
end
