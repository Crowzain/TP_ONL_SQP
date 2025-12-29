addpath(genpath('prob1'))
addpath(genpath('prob2'))
addpath(genpath('prob3'))


tol = 1e-3;
max_iter = 100;

analytical_x_star1 = [-7.07107e-1; 2.92893e-1; 7.07107e-1];
analytical_x_star2 = [6.64029e-1; 4.05006e-1;-8.87139];
analytical_x_star3 = [3.512118; 0.216988; 3.552174];



% test case 1
[xk, lam, ~, flag] = SQP(@fprob1, @hprob1, [1, -1]', [], max_iter, tol, 0, []);
assert(norm([xk; lam]-analytical_x_star1) < tol)
assert(flag==-1)

% test case 2
[xk, lam, ~, flag] = SQP(@fprob1, @hprob1, [-3/2, 2]', [], max_iter, tol, 0, []);
assert(norm([xk; lam]-analytical_x_star1) < tol)
assert(flag==-1)

% test case 3
[xk, lam, ~, flag] = SQP(@fprob1, @hprob1, [-0.1, 1]', [], max_iter, tol, 0, []);
assert(norm([xk; lam]-analytical_x_star1) < tol)
assert(flag==-1)


% test case 4
[xk, lam, ~, flag] = SQP(@fprob2, @hprob2, [-1, 0]', 1, max_iter, tol, 0, []);
assert(norm([xk; lam]-analytical_x_star2) < tol)
assert(flag==-1)

% test case 5
[xk, lam, ~, flag] = SQP(@fprob3, @hprob3, [2,2,2]', [], max_iter, tol, 0, [], 0.0001);
assert(norm(xk-analytical_x_star3) < tol)
assert(flag==-1)

