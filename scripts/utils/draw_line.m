function hl = draw_line(l, xl, varargin)
% DRAW_LINE  Draw the line a x + b y + c = 0 for x in the range xl.
%
%   draw_line(l, [1 w], 'Color', 'r')    across the whole image
%
% From a x + b y + c = 0: y = -(a x + c)/b, or the vertical line x = -c/a
% when b = 0. Extra arguments are passed to plot (or xline).
% hl = handle of the line (for legends).

if abs(l(2)) > 1e-10
    hl = plot(xl, -(l(1)*xl + l(3)) / l(2), varargin{:});
else
    hl = xline(-l(3)/l(1), varargin{:});
end
end
