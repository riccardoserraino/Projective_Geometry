function [P, Q] = mirrored_sift_pairs(im, minLen, useResize, s)
% MIRRORED_SIFT_PAIRS  Candidate symmetric pairs: SIFT on the image and on
% its mirrored copy.
%
%   [P, Q] = mirrored_sift_pairs(im, minLen, useResize, s)
%
%   im         colour image
%   minLen     [px] shorter pairs are discarded (point matched with
%              itself, or segment too short for a reliable direction)
%   useResize  true = SIFT on a smaller copy of the image (faster)
%   s          scale of the smaller copy (0.5 = half), only if useResize
%   P, Q       3 x n candidate pairs, Q(:,i) matched with P(:,i)
%
% SIFT is invariant to rotation and scale but not to reflection: the
% patch around P' is the mirror of the patch around P, so they match only
% if one of the two images is mirrored.

if ~useResize, s = 1; end
g = imresize(rgb2gray(im), s);
gm = fliplr(g);

[f1, k1] = extractFeatures(g, detectSIFTFeatures(g));
[f2, k2] = extractFeatures(gm, detectSIFTFeatures(gm));
% MatchThreshold = 100: only the ratio test selects the matches
m = matchFeatures(f1, f2, 'MaxRatio', 0.8, 'MatchThreshold', 100);
a = double(k1.Location(m(:, 1), :))';
b = double(k2.Location(m(:, 2), :))';

b(1, :) = size(g, 2) + 1 - b(1, :);     % undo the mirroring
a = (a - 0.5) / s + 0.5;                % back to full size pixels
b = (b - 0.5) / s + 0.5;

ok = vecnorm(a - b) > minLen;
P = [a(:, ok); ones(1, sum(ok))];
Q = [b(:, ok); ones(1, sum(ok))];
end
