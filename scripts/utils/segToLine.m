% -------------------------------------------------------------------------
% LAB FUNCTION - taken from the lab material of the course
% "Image Analysis and Computer Vision" (IACV), Politecnico di Milano,
% lab sessions by Luca Magri.
% Copied into this homework without changes to the code.
% -------------------------------------------------------------------------

function [l] = segToLine(pts)
% convert the endpoints of a line segment to a line in homogeneous
% coordinates.
%
% pts are the endpoits of the segment: [x1 y1;
%                                       x2 y2]

% convert endpoints to cartesian coordinates
a = [pts(1,:)';1];
b = [pts(2,:)';1];
l = cross(a,b);
l = l./norm(l);
end