function lsqr_crossover(m,n,kinds,gam,repeats,tol,d,kappa,mixb,maxitRaw)
% All preconditioners from lsqr_sampling.m vs direct solvers on one m-by-n matrix.
% Prints median total / setup / solve time (ms), iterations, and accuracy.
%
%   kinds : cell array of method names, any of
%           'DirectQR' (dense only, explicit Q), 'QlessQR', 'NormalChol',
%           'Raw', 'Jacobi', 'Uniform', 'RowNorm2', 'JacobiRows', 'Mix', 'Leverage'
%   gam   : one entry per method; s = gam*n sampled rows (NaN for non-sampling methods)
%   d = 0 : dense   A = G*diag(sigma)*V'           (G Gaussian, V orthogonal)
%   d > 0 : sparse  A = S*diag(sigma)              (S has d nonzeros per row)
%   mixb > 0 (sparse only): A = S*diag(sigma(perm))*V', V block-diagonal
%           orthogonal with mixb-by-mixb blocks, so that column scaling
%           alone cannot remove the ill-conditioning.
%   sigma = logspace(0,log10(kappa),n).
%   maxitRaw : iteration cap for Raw and Jacobi (Inf = 12*n, as for the others).
%   For sparse A, Leverage uses row norms of A/R (R from a Q-less QR)
%   instead of an explicit Q.
%
% Calls used for the December 22 runs:
%   all = {'DirectQR','QlessQR','NormalChol','Raw','Jacobi','Uniform','RowNorm2','JacobiRows','Mix','Leverage'};
%   lsqr_crossover(8192,128,all,[NaN NaN NaN NaN NaN 4 4 4 4 4],3,1e-8,0,1e3,0,Inf)
%   sp = {'QlessQR','NormalChol','Raw','Jacobi','Uniform','Uniform','RowNorm2','JacobiRows','Mix','Leverage'};
%   lsqr_crossover(65536,1024,sp,[NaN NaN NaN NaN 2 4 4 4 4 4],3,1e-8,8,1e3,0,Inf)   % sparse, column-scaled
%   lsqr_crossover(65536,1024,sp,[NaN NaN NaN NaN 2 4 4 4 4 4],3,1e-8,8,1e3,4,Inf)   % sparse, mixed
%   lsqr_crossover(262144,2048,{'QlessQR','NormalChol','Raw','Jacobi','Uniform','JacobiRows','Mix'}, ...
%                  [NaN NaN NaN NaN 4 4 4],3,1e-8,8,1e3,0,2000)                      % sparse, large
%   lsqr_crossover(65536,2048,{'QlessQR','Raw','Jacobi','Uniform','JacobiRows','Mix','Leverage'}, ...
%                  [NaN NaN NaN 4 4 4 4],3,1e-8,0,1e3,0,200)                         % dense, large n
st = rng; cleanup = onCleanup(@() rng(st));
maxit = 12*n; maxitRaw = min(maxit,maxitRaw);
rng(5); W = randn(512,16); if d > 0, W = sparse(W); end
for k = 1:numel(kinds), solveOnce(W,W*ones(16,1),kinds{k},64,tol,200,200); end
sigma = logspace(0,log10(kappa),n);
rng(42+n);
if d == 0
  G = randn(m,n); [V,~] = qr(randn(n),0); A = G*(sigma'.*V'); clear G
  R0 = triu(qr(A,0)); kappaA = cond(R0(1:n,1:n)); clear R0
else
  A = sparse(repmat((1:m)',d,1),randi(n,m*d,1),randn(m*d,1),m,n);
  if mixb > 0, Vc = cell(1,n/mixb); for i = 1:n/mixb, [Qb,~] = qr(randn(mixb)); Vc{i} = sparse(Qb); end, A = A*(spdiags(sigma(randperm(n))',0,n,n)*blkdiag(Vc{:})'); else, A = A*spdiags(sigma',0,n,n); end
  R0 = qr(A,0); kappaA = cond(full(R0)); clear R0
end
rng(888+n); xTrue = randn(n,1); b = A*xTrue;
K = numel(kinds); tot = nan(repeats,K); setu = tot; solv = tot; its = tot; rr = tot; er = tot;
for trial = 1:repeats
  rng(10000*n+trial); order = randperm(K);
  for k = order
    rng(1000*n+trial);
    s = round(gam(k)*n); if isnan(s), s = 0; end
    [x,it,setup,solve] = solveOnce(A,b,kinds{k},s,tol,maxit,maxitRaw);
    tot(trial,k) = setup+solve; setu(trial,k) = setup; solv(trial,k) = solve; its(trial,k) = it;
    rr(trial,k) = norm(A*x-b)/norm(b); er(trial,k) = norm(x-xTrue)/norm(xTrue);
  end
end
fprintf('m=%d n=%d m/n=%g nnz/row=%g mixb=%d cond(A)=%.4g tol=%.0e repeats=%d maxit=%d maxitRaw=%d\n',m,n,m/n,nnz(A)/m,mixb,kappaA,tol,repeats,maxit,maxitRaw);
for k = 1:K
  ok = rr(:,k) <= tol;
  fprintf('  %-10s g=%-3g total=%9.1f setup=%8.1f solve=%9.1f it=%5.0f maxrelres=%.1e maxrelerr=%.1e ok=%d/%d\n', ...
    kinds{k}, gam(k), median(tot(:,k)), median(setu(:,k)), median(solv(:,k)), median(its(:,k)), max(rr(:,k)), max(er(:,k)), sum(ok), repeats);
end
end

function [x,it,setup,solve] = solveOnce(A,b,kind,s,tol,maxit,maxitRaw)
[m,n] = size(A);
t = tic;
switch kind
  case 'DirectQR'
    [Q,R] = qr(A,0); setup = 1000*toc(t);
    t = tic; x = R\(Q'*b); solve = 1000*toc(t); it = NaN; return
  case 'QlessQR'
    if issparse(A)
      [C,R,p] = qr(A,b,0); x = zeros(n,1); x(p) = R\C;
    else
      Rb = triu(qr([A b],0)); x = Rb(1:n,1:n)\Rb(1:n,n+1);
    end
    setup = 0; solve = 1000*toc(t); it = NaN; return
  case 'NormalChol'
    [R,flag] = chol(full(A'*A));
    if flag ~= 0, x = NaN(n,1); else, x = R\(R'\(A'*b)); end
    setup = 0; solve = 1000*toc(t); it = NaN; return
  case 'Raw'
    setup = 0; [x,~,~,it] = lsqr(A,b,tol,maxitRaw); solve = 1000*toc(t); return
  case 'Jacobi'
    dcol = full(sqrt(sum(A.^2,1))); R = spdiags(dcol',0,n,n); setup = 1000*toc(t);
    t = tic; [x,~,~,it] = lsqr(A,b,tol,maxitRaw,R); solve = 1000*toc(t); return
  case 'Uniform'
    p = ones(m,1)/m;
  case 'RowNorm2'
    p = full(sum(A.^2,2));
  case {'JacobiRows','Mix'}
    dcol = full(sqrt(sum(A.^2,1)));
    if issparse(A), C = A*spdiags(1./dcol',0,n,n); else, C = A./dcol; end
    p = full(sum(C.^2,2))/n; clear C
    if strcmp(kind,'Mix'), p = 0.5/m + 0.5*p; end
  case 'Leverage'
    if issparse(A)
      R0 = qr(A,0); Qd = full(A)/full(R0); p = sum(Qd.^2,2); clear Qd R0
    else
      [Q,~] = qr(A,0); p = sum(Q.^2,2); clear Q
    end
end
p = p/sum(p);
edges = [0; cumsum(p)]; edges(end) = 1;
idx = discretize(rand(s,1),edges);
SA = full(A(idx,:)./sqrt(s*p(idx)));
[~,R] = qr(SA,0);
setup = 1000*toc(t);
if rcond(R) < 1e-12, solve = NaN; it = NaN; x = NaN(n,1); return, end
t = tic; [x,~,~,it] = lsqr(A,b,tol,maxit,R); solve = 1000*toc(t);
end
