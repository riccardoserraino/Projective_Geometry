% -------------------------------------------------------------------------
% LAB FUNCTION - taken from the lab material of the course
% "Image Analysis and Computer Vision" (IACV), Politecnico di Milano,
% lab sessions by Luca Magri.
% Copied into this homework without changes to the code.
% -------------------------------------------------------------------------

function theta = computeEuclideanAngles(l, m)
  cosTheta = (l(1) * m(1) + l(2) * m(2))/sqrt(sum(l(1:2).^2)*sum(m(1:2).^2));
  theta = acosd(cosTheta);
end
