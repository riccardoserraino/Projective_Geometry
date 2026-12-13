function plot_pairs(P, Q, colors, marker)
% PLOT_PAIRS  Draw the symmetric points on the current axes: P with
% label i, P' with label i'.
%
%   plot_pairs(P, Q, colors)        filled circles with labels
%   plot_pairs(P, Q, colors, 'x')   crosses, no labels
%
%   P, Q    cells (one per drawing) of 3 x n homogeneous points
%   colors  cell with one colour per drawing

if nargin < 4, marker = 'o'; end
% label offset = 2% of the spread of the points, so the labels stay next
% to their points at any scale (original image, rectified image, frame)
X = [P{:}, Q{:}];
off = 0.02 * max(max(X(1:2, :), [], 2) - min(X(1:2, :), [], 2));
hold on;
for k = 1:numel(P)
    n = size(P{k}, 2);
    plot([P{k}(1,:), Q{k}(1,:)], [P{k}(2,:), Q{k}(2,:)], marker, ...
        'Color', colors{k}, 'MarkerFaceColor', colors{k}, 'MarkerSize', 6);
    if marker == 'o'
        text(P{k}(1,:) + off, P{k}(2,:), compose('%d', 1:n), ...
            'Color', colors{k}, 'FontWeight', 'bold', 'FontSize', 8, 'Clipping', 'on');
        text(Q{k}(1,:) + off, Q{k}(2,:), compose('%d''', 1:n), ...
            'Color', colors{k}, 'FontWeight', 'bold', 'FontSize', 8, 'Clipping', 'on');
    end
end
end
