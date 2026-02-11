function phi = QFT(psi)
%QFT computes the quantuam Fourier transform of state |psi>, where |psi> is
% represented by vector form.
% psi is of length N = 2^nq, where nq is the number of qubits

if issparse(psi), psi = full(psi); end

N = size(psi,1);
phi = sqrt(N)*ifft(psi);
