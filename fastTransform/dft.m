function c = dft(u)
%DFT Discrete Fourier transform: Phi^{-1}
%Given u(x) with x = x_0, x_1, \cdots, x_{M-1} and M = 2N, where 
%         x_j = a + j h,   h = (b-a)/M,
% the discrete Fourier transform, denoted by c, of u = [u_0, u_1, \cdots, u_{M-1}] 
% is defined by the coefficients of the interpolation
%                     N-1
%       I_N u(x) =    sum  c_l  exp( i \mu_l (x-a) ),   \mu_l = 2\pi*l/(b-a)
%                   l = -N

M = size(u,1);
Su = u;
Su(2:2:end) = -u(2:2:end);  
c = 1/M*fft(Su);