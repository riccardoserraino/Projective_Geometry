function [x, moved] = snap_to_harris(corners, x, r)
% SNAP_TO_HARRIS  Move a clicked point to the strongest Harris corner
% within r pixels.
%
%   [x, moved] = snap_to_harris(corners, x, r)
%
%   corners  cornerPoints from detectHarrisFeatures (Location = sub-pixel
%            [x y] of each corner, Metric = its strength)
%   x        point [x; y; 1]
%   r        half size of the search window [pixels]
%   moved    true if the point was moved; false (x unchanged) if there is
%            no corner in the window (e.g. the point is on an edge)

d = abs(double(corners.Location) - x(1:2)');    % [|dx| |dy|] to each corner
in = find(d(:, 1) <= r & d(:, 2) <= r);          % corners in the window
moved = ~isempty(in);
if moved
    [~, best] = max(corners.Metric(in));
    x(1:2) = corners.Location(in(best), :)';
end
end
