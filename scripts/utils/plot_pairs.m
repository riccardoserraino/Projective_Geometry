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
hold on;
for k = 1:numel(P)
    n = size(P{k}, 2);
    plot([P{k}(1,:), Q{k}(1,:)], [P{k}(2,:), Q{k}(2,:)], marker, ...
        'Color', colors{k}, 'MarkerFaceColor', colors{k}, 'MarkerSize', 6);
    if marker == 'o'
        text(P{k}(1,:) + 25, P{k}(2,:), compose('%d', 1:n), ...
            'Color', colors{k}, 'FontWeight', 'bold', 'Clipping', 'on');
        text(Q{k}(1,:) + 25, Q{k}(2,:), compose('%d''', 1:n), ...
            'Color', colors{k}, 'FontWeight', 'bold', 'Clipping', 'on');
    end
end
end
