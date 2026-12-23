matrixSize = [8192, 128];
kappa = 1000;
gamma = 4;
repeats = 3;
tol = 1e-8;

validateattributes(matrixSize,{'numeric'},{'vector','numel',2,'integer','positive','finite'});
m = matrixSize(1);
n = matrixSize(2);
assert(m >= n && n >= 4,'Use m >= n >= 4 for the four singular value groups.');
assert(isscalar(kappa) && isfinite(kappa) && kappa > 1,'Use kappa > 1.');
s = round(gamma*n);
assert(s >= n,'Use gamma >= 1.');
maxit = 12*n;
regimes = ["Gaussian","Spread","Clustered"];
methods = ["Raw","Jacobi","Uniform","RowNorm2","JacobiRows","Mix","Leverage","DirectQR"];

rng(5);
W = randn(512,16);
for method = methods
    solveOnce(W,W*ones(16,1),method,64,tol,200);
end

rng(42+n);
G = randn(m,n);
[U,~] = qr(G,0);
[V,~] = qr(randn(n),0);
sigmaSpread = logspace(0,log10(kappa),n);
levels = logspace(0,log10(kappa),4);
group = 1 + floor(4*(0:n-1)/n);
sigmaClustered = levels(group);
rng(888+n);
xTrue = randn(n,1);

rows = {};
for regime = regimes
    switch regime
        case "Gaussian"
            A = G;
        case "Spread"
            A = (U .* sigmaSpread)*V';
        case "Clustered"
            A = (U .* sigmaClustered)*V';
    end
    b = A*xTrue;
    kappaA = cond(A);
    fprintf('%d x %d   %-10s   cond(A) = %.4g\n',m,n,char(regime),kappaA);

    for trial = 1:repeats
        rng(10000*n+trial);
        order = randperm(numel(methods));
        for j = order
            method = methods(j);
            rng(1000*n+trial);
            [x,it,flag,setup,solve] = solveOnce(A,b,method,s,tol,maxit);
            relRes = norm(A*x-b)/norm(b);
            relErr = norm(x-xTrue)/norm(xTrue);
            ok = relRes <= tol;
            rows(end+1,:) = {m,n,regime,method,trial,kappaA,setup,solve, ...
                setup+solve,it,relRes,relErr,flag,ok};
        end
    end
end

T = cell2table(rows,'VariableNames',{'m','n','Regime','Method','Trial', ...
    'KappaA','Setup_ms','Solve_ms','Total_ms','Iter','RelRes','RelErr','Flag','MetTol'});
T.Regime = string(T.Regime);
T.Method = string(T.Method);
T = sortrows(T,{'Regime','Method','Trial'});

[grp,S] = findgroups(T(:,{'m','n','Regime','Method'}));
S.Successes = splitapply(@sum,double(T.MetTol),grp);
S.Trials = splitapply(@numel,T.Trial,grp);
S.KappaA = splitapply(@median,T.KappaA,grp);
for col = ["Setup_ms","Solve_ms","Total_ms","Iter","RelRes","RelErr"]
    values = T.(col);
    values(~T.MetTol) = NaN;
    S.(col) = splitapply(@(v) median(v,'omitnan'),values,grp);
end

Comparison = table(methods','VariableNames',{'Method'});
for regime = regimes
    part = S(S.Regime == regime,:);
    [~,idx] = ismember(Comparison.Method,part.Method);
    Comparison.(regime+"_ms") = round(part.Total_ms(idx),3);
    Comparison.(regime+"_iter") = part.Iter(idx);
end
fprintf('\nMedian total time (ms) and iterations | %d trials | s = %d | tol = %.0e\n',repeats,s,tol);
fprintf('DirectQR has no iterations. NaN time means no trial met the tolerance.\n');
disp(Comparison)
if any(~T.MetTol)
    fprintf('Some trials missed the target. Check the success counts below.\n');
    disp(S(S.Successes < S.Trials,{'Regime','Method','Successes','Trials'}))
end
writetable(Comparison,'lsqr_comparison.csv');
writetable(S,'lsqr_summary.csv');
writetable(T,'lsqr_trials.csv');

function [x,it,flag,setup,solve] = solveOnce(A,b,method,s,tol,maxit)
    [m,n] = size(A);
    t = tic;
    switch method
        case "Raw"
            R = [];
        case "Jacobi"
            d = sqrt(sum(A.^2,1));
            R = spdiags(d',0,n,n);
        case "DirectQR"
            [Q,R] = qr(A,0);
        otherwise
            p = rowProb(A,method);
            edges = [0; cumsum(p)];
            edges(end) = 1;
            idx = discretize(rand(s,1),edges);
            SA = A(idx,:) ./ sqrt(s*p(idx));
            [~,R] = qr(SA,0);
            if rcond(R) < 1e-12
                setup = 1000*toc(t);
                solve = NaN; it = NaN; flag = -1; x = NaN(n,1);
                return
            end
    end
    setup = 1000*toc(t);
    if method == "Raw"
        setup = 0;
    end

    t = tic;
    if method == "DirectQR"
        x = R \ (Q'*b);
        it = NaN; flag = 0;
    elseif method == "Raw"
        [x,flag,~,it] = lsqr(A,b,tol,maxit);
    else
        [x,flag,~,it] = lsqr(A,b,tol,maxit,R);
    end
    solve = 1000*toc(t);
end

function p = rowProb(A,method)
    [m,n] = size(A);
    switch method
        case "Uniform"
            p = ones(m,1)/m;
        case "RowNorm2"
            p = sum(A.^2,2);
        case {"JacobiRows","Mix"}
            C = A ./ sqrt(sum(A.^2,1));
            p = sum(C.^2,2)/n;
            if method == "Mix"
                p = 0.5/m + 0.5*p;
            end
        case "Leverage"
            [Q,~] = qr(A,0);
            p = sum(Q.^2,2);
        otherwise
            error('Unknown sampling method')
    end
    p = p/sum(p);
end
