function u = idft(c)
% Phi
M = size(c,1);
u = ifft(c);
u(2:2:end) = -u(2:2:end);
u = M*u;