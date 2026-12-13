% -------------------------------------------------------------------------
% LAB FUNCTION - taken from the lab material of the course
% "Image Analysis and Computer Vision" (IACV), Politecnico di Milano,
% lab sessions by Luca Magri.
% Copied into this homework without changes to the code.
% -------------------------------------------------------------------------

function [m_normalized,T] = precondition(m)
% [m_normalized,T] = normalize2D(m)
% normalize 2D points in homogenous coordinates in order to have
% zero mean and and a mean distance to the center equal to sqrt(2).
% The function returns the normalized points m_normalized and the
% transformation performing the normalization.
%
% Reference: In defense of the eight point algorithm
% http://dx.doi.org/10.1109/34.601246
%
% .\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.
%  
%   Image Analysis and Computer Vision
%   Politecnico di Milano
%   Luca Magri
%
% .\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.\\°//.
%%
assert(size(m,1)==3,'Points must be in homogeneous coordinates')
%%
num_points = size(m,2);
m = m./repmat(m(3,:),3,1);

centroid = mean(m,2);
% distance from the centroid
scale = mean(sqrt(sum((m-repmat(centroid,1,num_points)).^2,1)));

T = diag([sqrt(2)/scale;sqrt(2)/scale;1]);
T(1:2,3)=-sqrt(2)*centroid(1:2)/scale;
m_normalized = T*m;
end

