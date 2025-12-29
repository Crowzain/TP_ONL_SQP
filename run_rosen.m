function [error, time, sol, xk, lam, k, flag] = run_rosen(seed)
    tol = 1e-4;
    max_iter = 10;

    s = 4;
    tic
    [xk, lam, k, flag] = SQP(@frosen, @hprob4, repmat([-1.2, 1], 1,s)', [], max_iter, tol, 1, seed);
    time = toc;
    error = min(norm(xk - [-1;ones(2*s-1,1)]), norm(xk - ones(2*s,1)));
    sol = xk(1)>0;
    return
end