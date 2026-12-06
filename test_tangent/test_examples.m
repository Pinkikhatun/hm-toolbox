% test matrices of
%   N. Amsel, T. Chen, F. Duman Keles, D. Halikias, C. Musco, C. Musco,
%   "Quasi-optimal hierarchically semi-separable matrix approximation",
%   SIAM J. Matrix Anal. Appl. 47(2), 2026.
%
%   'banded_inverse'    A = M^{-1}, M random banded, N = 4096, b = 17, L = 9, k = 8
%   'schur_grid'        Schur complement of an N x 51 grid-graph Laplacian
%                       onto the separator V3, N = 1280
%   'boundary_integral' Laplace Neumann BIE on the starfish domain (starfish.csv)
%   'rand_decay'        hssgallery('rand') with decaying off-diagonal ranks
%   'rand_noise'        hssgallery('rand', n, 16) + 1e-10 * randn(n)

clear;
clc;

this_file = mfilename('fullpath');
repo_root = fileparts(fileparts(this_file));
addpath(repo_root);
addpath(genpath(fullfile(repo_root, 'manopt', 'manopt')));

%% list of test matrices to run
% tests = {'schur_grid', 'boundary_integral', 'banded_inverse'};
tests = {'rand_decay', 'rand_noise'};      

% Path to starfish.csv; Only needed for 'boundary_integral'.
starfish_csv = fullfile(repo_root, 'starfish.csv');

p = 2;                         % oversampling for the randomized constructor
results = struct([]);

for t = 1:numel(tests)
    name = tests{t};
    fprintf('\n=============================================================\n');
    fprintf(' Test matrix: %s\n', name);
    fprintf('=============================================================\n');

    %% Build the test matrix
    rng(1);
    [Afull, Afun, Atfun, k, leaf, maxiter] = build_test_matrix(name, starfish_csv);
    n = size(Afull, 1);
    normA = norm(Afull, 'fro');
    L = round(log2(n / leaf));

    % Leaf size fixes the depth of the cluster tree: n / leaf = 2^L.
    hssoption('block-size', leaf);

    fprintf('  Size N            : %d\n', n);
    fprintf('  Levels L          : %d   (leaf size %d)\n', L, leaf);
    fprintf('  HSS rank k        : %d\n', k);
    fprintf('  ||A||_F           : %.6e\n', normA);

    %%  Randomized HSS constructor (Martinsson 2011)
    tic;
    B = hss('handle', Afun, Atfun, Afull, n, n, k, p);
    B = proper(B);
    time_rand = toc;
    err_B = norm(full(B) - Afull, 'fro') / normA;

    fprintf('\nRandomized construction:\n');
    fprintf('  Time              : %.4f s\n', time_rand);
    fprintf('  HSS rank          : %d\n', hssrank(B));
    fprintf('  Relative error    : %.6e\n', err_B);

    %%  Riemannian gradient descent, initialized at B
    H = B;
    H.Rl = [];
    H.Rr = [];
    err_H = norm(full(H) - Afull, 'fro') / normA;

    problem = struct();
    problem.M = hssfixedrankfactory(H);
    problem.cost  = @(X) objective(X, Afull);
    problem.egrad = @(X) hss_euclidean_gradient_mf(X, Afull);

    metrics = struct();
    metrics.relres = @(X) norm(full(X) - Afull, 'fro') / normA;

    options = struct();
    options.maxiter = maxiter;
    options.tolgradnorm = 1e-6 * normA;     % scale-aware stopping tolerance
    options.minstepsize = 1e-10;
    options.verbosity = 1;
    options.linesearch = @linesearch;
    options.ls_contraction_factor = 0.5;
    options.ls_suff_decr = 1e-4;
    options.ls_optimism = 1.5;
    options.ls_max_steps = 50;
    options.statsfun = statsfunhelper(metrics);

    G0 = problem.M.egrad2rgrad(H, problem.egrad(H));
    gnorm0 = problem.M.norm(H, G0);
    if gnorm0 > 0
        options.ls_initial_stepsize = gnorm0;
    end

    tic;
    [X, final_cost, info] = steepestdescent(problem, H, options);
    time_rgd = toc;
    err_X = norm(full(X) - Afull, 'fro') / normA;

    fprintf('\nRiemannian optimization:\n');
    fprintf('  Time              : %.4f s  (%d iterations)\n', time_rgd, numel(info) - 1);
    fprintf('  HSS rank          : %d\n', hssrank(X));
    fprintf('  Relative error    : %.6e\n', err_X);
    fprintf('  Final objective   : %.6e\n', final_cost);

    fprintf('\nComparison:\n');
    fprintf('  Randomized  B     : %.6e\n', err_B);
    fprintf('  RGD         X     : %.6e\n', err_X);
    fprintf('  Error reduction   : %.2f %%\n', 100 * (err_B - err_X) / err_B);
    fprintf('  Ratio err_B/err_X : %.3f\n', err_B / err_X);

    %%  Store results
    results(t).name      = name;
    results(t).N         = n;
    results(t).L         = L;
    results(t).k         = k;
    results(t).err_rand  = err_B;
    results(t).err_rgd   = err_X;
    results(t).time_rand = time_rand;
    results(t).time_rgd  = time_rgd;
    results(t).iters     = numel(info) - 1;
    results(t).relres    = [info.relres];

    %%  Convergence plot
    % figure('Name', name);
    % semilogy(0:numel(info)-1, [info.relres], 'o-', 'MarkerSize', 3);
    % hold on;
    % yline(err_B, '--', 'randomized');
    % xlabel('Iteration');
    % ylabel('||X - A||_F / ||A||_F');
    % title(sprintf('RGD on %s  (N = %d, L = %d, k = %d)', ...
    %     strrep(name, '_', '\_'), n, L, k));
    % grid on;
end

%%  Summary table
fprintf('\n\n%-18s %6s %3s %4s %13s %13s %9s %10s %10s\n', ...
    'test', 'N', 'L', 'k', 'err(rand)', 'err(RGD)', 'ratio', 't_rand', 't_RGD');
for t = 1:numel(results)
    r = results(t);
    fprintf('%-18s %6d %3d %4d %13.4e %13.4e %9.3f %10.3f %10.3f\n', ...
        r.name, r.N, r.L, r.k, r.err_rand, r.err_rgd, ...
        r.err_rand / r.err_rgd, r.time_rand, r.time_rgd);
end


%% =====================================================================
%  Local functions
%  =====================================================================

function value = objective(X, Afull)
    R = full(X) - Afull;
    value = 0.5 * norm(R, 'fro')^2;
end

function [Afull, Afun, Atfun, k, leaf, maxiter] = build_test_matrix(name, starfish_csv)
% Returns the dense matrix, its matvec handles, the HSS rank k, the leaf
% size (n / 2^L) and an RGD iteration budget.
    switch name

        case 'banded_inverse'
            %  N = 4096, bandwidth b = 2*8+1 = 17, L = 9, k = 8.
            %  A = SparseInverse(banded_gaussian(2^12, 8)).
            % Products with A use a sparse factorization of M.
            N = 2^12;  half_bw = 8;
            M = banded_gaussian(N, half_bw);
            dM  = decomposition(M);
            dMt = decomposition(M');
            Afun  = @(v) dM  \ v;
            Atfun = @(v) dMt \ v;
            Afull = dM \ eye(N);
            k = 8;  leaf = N / 2^9;  maxiter = 300;

        case 'schur_grid'
            %  N x 51 grid, separator V3 is the
            % middle column of the 51-direction. N = 10 * 2^7 = 1280.
            % Repo uses L = 6, k = 10 (leaf 20); the paper text states
            % L = 9, k = 8, which does not divide N = 1280 evenly.
            N = 1280;  m = 51;
            Afull = grid_schur_complement(N, m);
            Afun  = @(v) Afull * v;
            Atfun = @(v) Afull' * v;
            k = 10;  leaf = N / 2^6;  maxiter = 500;

        case 'boundary_integral'
            % Matrix of (1/2) I + S' for the starfish domain,
            % written by the authors' star.m to starfish.csv.
            % N = 1664, L = 5, k = 30.
            if ~isfile(starfish_csv)
                error(['starfish.csv not found at %s.\n' ...
                       'Download it from github.com/NoahAmsel/HSS-approximation ' ...
                       'or run their star.m (needs chunkIE).'], starfish_csv);
            end
            Afull = readmatrix(starfish_csv);
            N = size(Afull, 1);
            Afun  = @(v) Afull * v;
            Atfun = @(v) Afull' * v;
            k = 30;  leaf = N / 2^5;  maxiter = 500;

        % case 'hard'
        %     % Theorem 3.7 / Appendix A.2 (repo: factor2_example(16, 0.1)).
        %     % N = 32, L = 4, k = 1, delta = 0.1.
        %     blocks = 16;  delta = 0.1;
        %     Afull = factor2_example(blocks, delta);
        %     Afun  = @(v) Afull * v;
        %     Atfun = @(v) Afull' * v;
        %     k = 1;  leaf = 2;  maxiter = 1000;

        case 'rand_decay'
            % hm-toolbox example: rank-1 HSS terms with weights 2^-j.
            N = 512;  hssoption('block-size', 16);
            A = hssgallery('rand', N, 1);
            for j = 1:20
                A = A + hssgallery('rand', N, 1) / 2^j;
            end
            Afull = full(A);
            Afun  = @(v) Afull * v;
            Atfun = @(v) Afull' * v;
            k = 5;  leaf = 16;  maxiter = 200;

        case 'rand_noise'
            % hm-toolbox example: exact HSS rank 16 plus small dense noise.
            N = 256;  hssoption('block-size', 16);
            A0 = hssgallery('rand', N, 16);
            Afull = full(A0) + 1e-10 * randn(N);
            Afun  = @(v) Afull * v;
            Atfun = @(v) Afull' * v;
            k = 10;  leaf = 16;  maxiter = 1000;

        otherwise
            error('Unknown test matrix "%s".', name);
    end

    if abs(leaf - round(leaf)) > 0
        error('Leaf size N/2^L must be an integer (got %g).', leaf);
    end
end

function M = banded_gaussian(N, half_bw)
% Sparse N x N matrix with i.i.d. N(0,1) entries on diagonals -half_bw..half_bw
    offsets = -half_bw:half_bw;
    M = spdiags(randn(N, numel(offsets)), offsets, N, N);
    % M = (M + M') / 2;
end

function A = grid_schur_complement(N, m)
% Graph Laplacian of the N x m grid graph; vertices are ordered so that the
% N-direction runs fastest. V1 = columns 1..s-1, V3 = column s (separator),
% V2 = columns s+1..m, with s = floor(m/2) + 1.  Returns
%   A = L33 - L31 L11^{-1} L13 - L32 L22^{-1} L23   (dense, N x N).
    path_lap = @(n) spdiags([-ones(n,1), 2*ones(n,1), -ones(n,1)], -1:1, n, n) ...
                    - sparse([1 n], [1 n], [1 1], n, n);   % graph Laplacian of a path
    LG = kron(speye(m), path_lap(N)) + kron(path_lap(m), speye(N));

    s  = floor(m / 2) + 1;                   % separator column (26 for m = 51)
    i1 = 1 : (s-1)*N;
    i3 = (s-1)*N + 1 : s*N;
    i2 = s*N + 1 : m*N;

    L11 = LG(i1, i1);  L13 = LG(i1, i3);
    L22 = LG(i2, i2);  L23 = LG(i2, i3);
    L33 = LG(i3, i3);

    % L11 and L22 are grounded Laplacians, hence SPD: use sparse Cholesky.
    d11 = decomposition(L11, 'chol');
    d22 = decomposition(L22, 'chol');

    A = full(L33);
    chunk = 128;                              
    for c0 = 1:chunk:N
        c = c0 : min(c0 + chunk - 1, N);
        A(:, c) = A(:, c) - L13' * (d11 \ full(L13(:, c))) ...
                          - L23' * (d22 \ full(L23(:, c)));
    end
    A = (A + A') / 2;                         % remove rounding asymmetry
end

% function A = factor2_example(blocks, delta)
% % Hard matrix
% % 2 x 2 blocks: diagonal blocks 0, anti-diagonal blocks [0 1+delta; 1 0],
%     if mod(blocks, 2) ~= 0
%         error('Number of blocks must be even.');
%     end
%     A = zeros(2 * blocks);
%     for i = 1:blocks
%         for j = 1:blocks
%             rows = 2*i-1 : 2*i;
%             cols = 2*j-1 : 2*j;
%             if i == j
%                 continue;
%             elseif i + j == blocks + 1
%                 A(rows, cols) = [0, 1 + delta; 1, 0];
%             else
%                 A(rows, cols) = eye(2);
%             end
%         end
%     end
% end