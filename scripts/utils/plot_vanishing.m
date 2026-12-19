function xl = plot_vanishing(im, P, Q, v, colors)
% PLOT_VANISHING  Segments P-P' (solid), extended up to the vanishing
% point of their drawing (dashed), on the image.
%
%   xl = plot_vanishing(im, P, Q, v, colors)
%
%   P, Q    cells (one per drawing) of 3 x n homogeneous points
%   v       3 x K, column k = vanishing point of drawing k (v(3,k) = 1)
%   xl      x limits of the view (image + vanishing points, 5% margin)

[h, w, ~] = size(im);
xl = [min([1, v(1, :)]), max([w, v(1, :)])];
yl = [min([1, v(2, :)]), max([h, v(2, :)])];
xl = xl + [-1 1] * 0.05 * diff(xl);
yl = yl + [-1 1] * 0.05 * diff(yl);

imshow(im); hold on;
for k = 1:numel(P)
    o = ones(1, size(P{k}, 2));
    plot([P{k}(1,:); Q{k}(1,:)], [P{k}(2,:); Q{k}(2,:)], '-', ...
        'Color', colors{k}, 'LineWidth', 1.5);
    plot([P{k}(1,:); v(1,k)*o], [P{k}(2,:); v(2,k)*o], '--', 'Color', colors{k});
    plot(v(1,k), v(2,k), 'o', 'Color', colors{k}, 'MarkerSize', 6, 'MarkerFaceColor', colors{k});
end
axis on; axis([xl, yl]);
end
