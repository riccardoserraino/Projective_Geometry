function [X, idx] = axis_points_from_pairs(P, Q, center, maxDist)
% AXIS_POINTS_FROM_PAIRS  Image points of the symmetry axis obtained from
% intersections of symmetric lines (no vanishing point needed).
%
%   [X, idx] = axis_points_from_pairs(P, Q, center, maxDist)
%
%   P, Q     3 x n homogeneous points (symmetric pairs, n >= 2)
%   center   [x; y] centre of the image
%   maxDist  points farther than this from the centre are discarded
%            (they come from almost parallel lines: badly conditioned)
%   X        3 x m points on the image of the axis (third coordinate = 1)
%   idx      3 x m, column [i; j; t]: X(:,c) comes from pairs i and j,
%            t = 1 for lines P_i P_j and P'_i P'_j,
%            t = 2 for lines P_i P'_j and P'_i P_j
%
% Theory: the reflection maps the line P_i P_j onto the line P'_i P'_j, so
% their intersection is mapped onto itself: it lies on the axis. Same for
% P_i P'_j and P'_i P_j. Incidence is preserved by the projection, so
%   x = (p_i x p_j) x (p'_i x p'_j)   and   y = (p_i x p'_j) x (p'_i x p_j)
% are points of the image of the axis.

n = size(P, 2);
X = zeros(3, 0);
idx = zeros(3, 0);
for i = 1:n-1
    for j = i+1:n
        % lines through two points with the lab function segToLine,
        % intersections of two lines with the cross product
        x = cross(segToLine([P(1:2,i)'; P(1:2,j)']), segToLine([Q(1:2,i)'; Q(1:2,j)']));
        y = cross(segToLine([P(1:2,i)'; Q(1:2,j)']), segToLine([Q(1:2,i)'; P(1:2,j)']));
        z = [x, y];
        for t = 1:2
            if abs(z(3,t)) > 1e-12 * norm(z(:,t))       % not at infinity
                zt = z(:,t) / z(3,t);
                if norm(zt(1:2) - center(:)) < maxDist
                    X(:, end+1) = zt;                   %#ok<AGROW>
                    idx(:, end+1) = [i; j; t];          %#ok<AGROW>
                end
            end
        end
    end
end
end
