function u = SchrodingerizationODE(A,b,u0,t,dp)
% Solve linear ODEs by Schrodingerization:
%     du
%    ---- = Au + b,  u(0) = u0
%     dt

% b = 0: b = []

% default
if nargin<1
    A = [-2 1; 1 -2];
    b = [1;1];
    u0 = [1;2];
    t = 1;
    dp = 1e-1;
end
if nargin==4
    dp = 1e-1;
end

N = size(A,1);
if N<20
    isExact = true; % compute the exact solution by expm
end

%% Decomposition of A
H1 = (A+A')/2;   H2 = (A-A')/(2*1i);

%% Domain of p
lam = abs(eigs(H1,1));
L = lam*t + log(1/dp);
R = L;
Np = ceil((R+L)/dp);

%% Parameters
% mu
M = 2*Np;
p0 = -abs(L);  pN = R;
p = linspace(p0,pN,M+1)';
mu = 2*pi*(-Np:Np-1)/(pN-p0);
% Gauss quadrature
[s,w] = GaussQuadpts(10,0,t);
ng = length(w);
% index for restore
id = find(p>0); id = id(1);
% extension function
psi = exp(-abs(p(1:end-1)));
ipsi = dft(psi);

%% Modification of right-hand side
if ~isempty(b) && isnumeric(b)
    b = @(t) b + zeros(N,1)*t;
end

%% Loop of sub-systems
What = zeros(N,M);
for i = 1:M  % l-th
    fprintf('The %3d -th block with %3d blocks \n', i,M)
    % diagonalization
    H = mu(i)*H1 - H2;
    [V,D] = eig(full(H));  lam = diag(D);
    % solution of the diagonalized system
    Wu = V\u0;
    if isempty(b)
        for j = 1:ng
            sj = s(j);
            Dj = exp(1i*lam*sj);
            Vb = V\b(sj);
            Wu = Wu + w(j)*diag(Dj)*Vb;
        end
    end
    % vhat
    expLam = exp(-1i*lam*t);
    What(:,i) = ipsi(i)*V*(diag(expLam)*Wu);
end
W = (idft(What.')).';

%% Restore
u = real(exp(p(id))*W(:,id));

%% Exact solution
if isExact
    ue = expm(A*t)*u0;
    if isempty(b)
        for j = 1:ng
            sj = s(j);
            ue = ue + w(j)*expm(A*(t-sj))*b(sj);
        end
    end
    Err = norm(u-ue);
    fprintf('\n Err = ||u-ue|| = %.4e \n', Err);
end