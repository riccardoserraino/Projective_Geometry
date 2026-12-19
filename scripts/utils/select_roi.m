function roi = select_roi(im, names, colors, file, redo)
% SELECT_ROI  Region of each drawing: a 4-corner polygon drawn by hand.
%
%   roi = select_roi(im, names, colors, file, redo)
%
%   names, colors  cells, one per drawing
%   file           .mat file where the polygons are saved: the next runs
%                  load them instead of asking again
%   redo           true = draw them again even if the file exists
%   roi            cell, roi{k} = 4 x 2 corners [x y] of drawing k
%
% Keeping only the pairs inside the polygon of a drawing removes most of
% the wrong matches and tells which drawing each pair belongs to.

if exist(file, 'file') && ~redo
    load(file, 'roi');
    return
end

roi = cell(1, numel(names));
for k = 1:numel(names)
    fig = figure; imshow(im);
    % 1. four clicks
    title(sprintf('%s: click 4 corners', upper(names{k})), 'Color', colors{k});
    hold on;
    c = zeros(4, 2);
    for i = 1:4
        p = drawpoint('Color', colors{k});
        c(i, :) = p.Position;
        delete(p);
        plot(c(1:i, 1), c(1:i, 2), 'o-', 'Color', colors{k}, 'LineWidth', 1.5);
    end
    delete(findobj(gca, 'Type', 'line'));
    % 2. editable polygon: drag the corners, then Done
    h = drawpolygon('Position', c, 'Color', colors{k});
    title(sprintf('%s: drag corners if needed, then Done', upper(names{k})), ...
        'Color', colors{k});
    uicontrol(fig, 'Style', 'pushbutton', 'String', 'Done', ...
        'Units', 'normalized', 'Position', [0.45 0.01 0.1 0.05], ...
        'Callback', @(~, ~) uiresume(fig));
    uiwait(fig);
    roi{k} = h.Position;
    close(fig);
end
save(file, 'roi');
end
