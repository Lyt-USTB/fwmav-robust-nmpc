function R = rotationX(angle)
%ROTATIONX Rotation matrix about the x axis.

ca = cos(angle);
sa = sin(angle);
R = [1 0 0;0 ca -sa;0 sa ca];
end
