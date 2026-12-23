A1 = diag([ones(1,100), 1e6*ones(1,100)]);
A2 = diag([1:100,       1e6*ones(1,100)]);
b = ones(200,1);

% Condition number
cond(A1)
cond(A2)

% Eigenvalue distribution
lambda1 = eig(A1'*A1);
lambda2 = eig(A2'*A2);

figure
semilogy(lambda1,'bo')
hold on
semilogy(lambda2,'r.')
legend('A1','A2')
ylabel('Eigenvalue')
xlabel('Index')
grid on

% LSQR
[~,~,~,iter1] = lsqr(A1,b,1e-10,1000)
[~,~,~,iter2] = lsqr(A2,b,1e-10,1000)