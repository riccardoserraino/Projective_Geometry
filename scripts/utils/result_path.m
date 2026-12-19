function [dirName, matFile, tag] = result_path(root, point, imgName, useAuto)
% RESULT_PATH  Folder and .mat file of the results of one point.
%
%   [dirName, matFile, tag] = result_path(root, 'point2', 'img1', true)
%
%   useAuto = false (clicked pairs):  results/<point>/<imgName>/<point>_results.mat
%   useAuto = true  (SIFT + RANSAC):  results/<point>_auto/<imgName>/<point>_auto_results.mat
%   tag = 'clicked' or 'auto', for titles and .txt files
% The folder is not created here.

if useAuto
    name = [point, '_auto'];
    tag = 'auto';
else
    name = point;
    tag = 'clicked';
end
dirName = fullfile(root, 'results', name, imgName);
matFile = fullfile(dirName, [name, '_results.mat']);
end
