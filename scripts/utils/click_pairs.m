function [P, Q] = click_pairs(im, nPairs, colors, names)
% CLICK_PAIRS  Select by hand nPairs pairs of points (P, P')
% for each drawing, with drawpoint (same as lab session E3d).
%
%   [P, Q] = click_pairs(im, nPairs, colors, names)
%
%   im      image
%   nPairs  number of pairs for each drawing
%   colors  cell with one colour per drawing, e.g. {'r', 'b'}
%   names   cell with one name per drawing, e.g. {'painting', 'house'}
%
%   P, Q    cells (one per drawing): P{k}, Q{k} are 3 x nPairs homogeneous
%           points, Q{k}(:,i) is paired with P{k}(:,i)
%
% How to use the figure:
%   a) for each pair click P, then P' (roughly is fine);
%   b) zoom in with the toolbar of the figure (magnifier icon), turn the
%      zoom off, drag each point to the exact spot;
%   c) press the "Done" button.

K = numel(colors);              % number of drawings
fig = figure; clf;
imshow(im); hold on;
hp = cell(K, nPairs);           % handles of the points P
hq = cell(K, nPairs);           % handles of the points P'
for k = 1:K
    for i = 1:nPairs
        title(sprintf('%s, pair %d of %d: click P', names{k}, i, nPairs));
        hp{k, i} = drawpoint('Color', colors{k}, 'Label', sprintf('%d', i));
        title(sprintf('%s, pair %d of %d: click P''', names{k}, i, nPairs));
        hq{k, i} = drawpoint('Color', colors{k}, 'Label', sprintf('%d''', i));
    end
end

title('Zoom in and drag the points to the exact spot, then press Done');
uicontrol('Style', 'pushbutton', 'String', 'Done', 'FontSize', 12, ...
    'Units', 'normalized', 'Position', [0.01 0.01 0.1 0.06], ...
    'Callback', @(src, ~) uiresume(ancestor(src, 'figure')));
uiwait(fig);

% final positions of the points (homogeneous, third coordinate = 1)
P = cell(1, K);
Q = cell(1, K);
for k = 1:K
    P{k} = ones(3, nPairs);
    Q{k} = ones(3, nPairs);
    for i = 1:nPairs
        P{k}(1:2, i) = hp{k, i}.Position';
        Q{k}(1:2, i) = hq{k, i}.Position';
    end
end
close(fig);
end
