function y = rkstep(F,y,h)
k1 = F(y);
k2 = F(y + h * k1 / 2);
k3 = F(y + h * k2 / 2);
k4 = F(y + h * k3);
y = y + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6;
end