%% TEST_DECAY
% Riemannian gradient descent for the matrix-nearness problem
%
%       min_{X in M_HSS}  f(X) = 0.5*||X - A||_F^2
%
% using the HSSFIXEDRANKFACTORY manifold and Manopt's STEEPESTDESCENT.

clear;
clc;

this_file = mfilename('fullpath');
repo_root = fileparts(fileparts(this_file));
addpath(repo_root);
addpath(genpath(fullfile(repo_root, 'manopt', 'manopt')));



%%


n = 256;
% hssoption('block-size', 32);
%2048;

%% First case with Example: generate a matrix with decaying singular values in the
% off-diagonal blocks

% A = hssgallery('rand', n, 1);
% A0=A;
% for j = 1 : 20
%     A = A + hssgallery('rand', n, 1) / 2^j;
% end
%% Second Example 
tol = 1e-10;

A0 = hssgallery('rand', n, 16);
A = full(A0) + tol * randn(n);

Afull = full(A);
normA = norm(Afull, 'fro');
%%
% Recover a truncated approximation with the randomized constructor, with
% target rank k and oversampling p; the handle constructor applies the
% algorithm described here:
% [1] Martinsson, Per-Gunnar. "A fast randomized algorithm for computing a
%     hierarchically semiseparable representation of a matrix." SIAM
%     Journal on Matrix Analysis and Applications 32.4 (2011): 1251-1274
k = 10;
p = 2;
B = hss('handle', @(v) A * v, @(v) A' * v, full(A), ...
    size(A, 1), size(A, 2), k, p);
B=proper(B);
% Print the error of this approximation
err_B = norm(B - A, 'fro') / norm(A, 'fro');
fprintf('Frobenius norm error for the randomized constructor at rank k = %d: %e\n', k, err_B);

% TODO: check if Riemannian optimization can improve this. Other examples
% should be tested as well, for instance 
% 
% full(hssgallery('rand') + tol * randn(...))
%
% What are the performances? What is the bottleneck of the computation?

H= B;
%% Implenting RGD method
% H = hssgallery('rand', n, k);
H.Rl= [];
H.Rr= [];

err_H = norm(full(H) - Afull, 'fro') / normA;

problem.M = hssfixedrankfactory(H);
problem.cost = @(X) objective(X, Afull);

% Ambient Euclidean gradient in the HSS representation.
problem.egrad = @(X) hss_euclidean_gradient_mf(X, A);

%% 5. Configure Manopt

metrics.relres = @(X) norm(full(X) - Afull, 'fro') / normA;

options.maxiter = 1000;
options.tolgradnorm = 1e-2;
options.minstepsize = 1e-6;
options.verbosity = 2;

options.linesearch = @linesearch;
options.ls_contraction_factor = 0.5;
options.ls_suff_decr = 1e-4;
options.ls_optimism = 1.5;
options.ls_max_steps = 50;

options.statsfun = statsfunhelper(metrics);

% Initial trial step; verify the convention used by @linesearch.
G0 = problem.M.egrad2rgrad(H, problem.egrad(H));

if problem.M.norm(H, G0) > 0
    options.ls_initial_stepsize = problem.M.norm(H, G0);
end

%% 6. Run Riemannian gradient descent

tic;
[X, final_cost, info] = steepestdescent(problem, H, options);
time_rgd = toc;

%% 7. Evaluate the results

err_X = norm(full(X) - Afull, 'fro') / normA;

fprintf('\nRiemannian optimization results:\n');
fprintf('  Runtime          : %.4f seconds\n', time_rgd);
fprintf('  Initial rank     : %d\n', hssrank(H));
fprintf('  Final rank       : %d\n', hssrank(X));
fprintf('  Initial error    : %.6e\n', err_H);
fprintf('  Final error      : %.6e\n', err_X);
fprintf('  Final objective  : %.6e\n', final_cost);

fprintf('\nApproximation comparison:\n');

% err_B = norm(full(B) - Afull, 'fro') / normA;
fprintf('  Randomized HSS B : %.6e\n', err_B);
fprintf('  Initial point H  : %.6e\n', err_H);
fprintf('  Optimized HSS X  : %.6e\n', err_X);

%% 8. Check first-order consistency

g = problem.M.egrad2rgrad(X, problem.egrad(X));
g2 = problem.M.inner(X, g, g);
fX = problem.cost(X);

fprintf('\nGradient consistency check:\n');
fprintf('       t       (f(X)-f(R_X(-t*g)))/(t*||g||^2)\n');

if g2 > 0
    for t = 10.^(-(2:6))
        eta = problem.M.lincomb(X, -t, g);
        Xt = problem.M.retr(X, eta);

        ratio = (fX - problem.cost(Xt)) / (t*g2);
        fprintf('  %8.1e       %12.6f\n', t, ratio);
    end
else
    fprintf('Gradient norm is zero or numerically negligible.\n');
end

%% Local function

function value = objective(X, Afull)
    R = full(X) - Afull;
    value = 0.5 * norm(R, 'fro')^2;
end