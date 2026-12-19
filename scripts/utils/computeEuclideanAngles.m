function theta = computeEuclideanAngles(l, m)
  cosTheta = (l(1) * m(1) + l(2) * m(2))/sqrt(sum(l(1:2).^2)*sum(m(1:2).^2));
  theta = acosd(cosTheta);
end
