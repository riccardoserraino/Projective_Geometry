function [P, Q, sel] = clean_pairs(P, Q, nSel, tol)
% CLEAN_PAIRS  Remove repeated pairs and choose nSel well spread ones.
%
%   [P, Q, sel] = clean_pairs(P, Q, nSel, tol)
%
%   P, Q  3 x n pairs (output: no repetitions, P = left point)
%   nSel  number of pairs to select
%   tol   [px] pairs closer than about tol are the same pair
%   sel   indices of the selected pairs

% 1. P on the left in every pair: P->P' and P'->P become equal
sw = P(1, :) > Q(1, :);
[P(:, sw), Q(:, sw)] = deal(Q(:, sw), P(:, sw));

% 2. remove repetitions (coordinates rounded to a grid of tol pixels)
[~, i] = unique(round([P(1:2, :); Q(1:2, :)]' / tol), 'rows');
P = P(:, i);
Q = Q(:, i);

% 3. farthest point selection: start from the longest pair, then add the
%    pair farthest from the chosen ones (a pair = 4-vector [P; P'])
X = [P(1:2, :); Q(1:2, :)];
[~, sel] = max(vecnorm(P - Q));
d = inf(1, size(X, 2));
while numel(sel) < min(nSel, size(X, 2))
    d = min(d, vecnorm(X - X(:, sel(end))));
    [~, sel(end+1)] = max(d);   %#ok<AGROW>
end
end
