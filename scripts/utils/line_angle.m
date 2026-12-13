function a = line_angle(l1, l2)
% LINE_ANGLE  Angle [deg, 0..90] between two image lines l1, l2.
% The angle between two lines is the angle between their normals (a, b).

n1 = l1(1:2);
n2 = l2(1:2);
a = acosd(min(1, abs(n1' * n2) / (norm(n1) * norm(n2))));
end
