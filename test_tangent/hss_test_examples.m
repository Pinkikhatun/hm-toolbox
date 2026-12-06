
function hss_test_examples()
% Generate and test matrix examples from Quasi-optimal HSS matrix approximation.

rng(1); 

%% test matrix 1. Random banded Gaussian matrix
N = 512;
bw = 5;
B = banded_gaussian(N, bw);

%% test matrix 2. Grid Schur complement
m = 32;
n = 16;
S = grid_schur_complement(m, n);

%% test matrix 3. Grid Schur complement with hierarchical levels
leaf_size = 4;
levels = 3;
S_levels = grid_schur_complement_levels(m, leaf_size, levels);

%%  Factor-2 example
blocks = 8;
eps_val = 1e-3;
F = factor2_example(blocks, eps_val);

%%  Factor-2 optimal solution
F_opt = factor2_optimal_solution(blocks);

%% Random HSS-type representation
level = 4;
r = 2;
diag_weight = 0.1;

H = random_hss(level, r, diag_weight);

disp('Dimensions of generated matrices:');
disp(['B: ', mat2str(size(B))]);
disp(['S: ', mat2str(size(S))]);
disp(['F: ', mat2str(size(F))]);
disp(['H level: ', num2str(H.level)]);

end


%% ============================================================
%  Sparse inverse: apply A^{-1} without forming the inverse
% =============================================================

function X = sparse_inverse(A, B)
    X = A \ B;
end

function X = sparse_inverse_transpose(A, B)
    X = A' \ B;
end


%% ============================================================
%  Random banded Gaussian matrix
% =============================================================

function A = banded_gaussian(N, half_bandwidth)

    A = sparse(N, N);

    for k = -half_bandwidth:half_bandwidth

        len = N - abs(k);
        v = randn(len, 1);

        if k >= 0
            i = (1:len)';
            j = i + k;
        else
            j = (1:len)';
            i = j - k;
        end

        A = A + sparse(i, j, v, N, N);
    end
end



%% ============================================================
%  Discrete 2D Laplacian with Neumann boundary conditions
% =============================================================

function L = grid_laplacian(m, n)

    % One-dimensional negative Laplacian with Neumann BC.
    Tm = spdiags([ones(m,1), -2*ones(m,1), ...
                  ones(m,1)], [-1,0,1], m, m);

    Tn = spdiags([ones(n,1), -2*ones(n,1), ...
                  ones(n,1)], [-1,0,1], n, n);

    % Neumann boundary corrections.
    Tm(1,1) = -1;
    Tm(m,m) = -1;

    Tn(1,1) = -1;
    Tn(n,n) = -1;

    % Kronecker sum, using the Python row-major ordering.
    L = kron(Tm, speye(n)) + kron(speye(m), Tn);

end


%% ============================================================
% Grid Schur complement
% =============================================================

function S = grid_schur_complement(m, n)

    L = grid_laplacian(m, n);

    j1 = n * floor(m/2);
    j2 = j1 + n;

    % Extract the matrix blocks.
    C11 = L(1:j1, 1:j1);
    C13 = L(1:j1, j1+1:j2);

    C22 = L(j2+1:end, j2+1:end);
    C23 = L(j2+1:end, j1+1:j2);

    C31 = L(j1+1:j2, 1:j1);
    C32 = L(j1+1:j2, j2+1:end);

    C33 = L(j1+1:j2, j1+1:j2);

    % Compute the Schur complement
    S = C33 ...
        - C31 * (C11 \ C13) ...
        - C32 * (C22 \ C23);

end


%% ============================================================
%  Grid Schur complement at different hierarchical levels
% =============================================================

function S = grid_schur_complement_levels( ...
                    partitioned_grid_dimension, leaf_size, levels)

    other_grid_dimension = leaf_size * 2^levels;

    S = grid_schur_complement( ...
        partitioned_grid_dimension, other_grid_dimension);

end


%% ============================================================
%  Factor-2 example
% =============================================================

function A = factor2_example(blocks, eps_val)

    assert(mod(blocks,2) == 0, ...
        'The number of blocks must be even.');

    off_diagonal = [0, 1+eps_val; 1, 0];

    I2 = eye(2);
    Z2 = zeros(2);

    A = zeros(2*blocks, 2*blocks);

    for j = 1:blocks
        for i = 1:blocks

            if i == j
                Bij = Z2;

            elseif i + j == blocks + 1
                Bij = off_diagonal;

            else
                Bij = I2;
            end

            rows = 2*j-1:2*j;
            cols = 2*i-1:2*i;

            A(rows, cols) = Bij;

        end
    end

end


%% ============================================================
%  Factor-2 optimal solution
% =============================================================

function F = factor2_optimal_solution(blocks)

    B = kron(speye(blocks), ones(2,1));

    Acore = 0.5 * ones(blocks, blocks);

    D = kron(speye(blocks), -ones(2,2));

    F = FourPartLens(B, Acore, B, D, 0);

end


%% ============================================================
% Random HSS-type recursive construction
% =============================================================

function H = random_hss(level, r, diag_weight)

    if nargin < 2
        r = 1;
    end

    if nargin < 3
        diag_weight = 0;
    end

    if level == 0

        H = FourPartLens([], eye(2*r), [], ...
                         zeros(2*r), 0);

        return;

    end

    % Number of blocks at the current level.
    nb = 2^level;

    % Construct U_l and V_l.
    U_l = sparse(2*r*nb, r*nb);
    V_l = sparse(2*r*nb, r*nb);

    for k = 1:nb

        rows = 2*r*(k-1)+1:2*r*k;
        cols = r*(k-1)+1:r*k;

        U_l(rows,cols) = randn(2*r,r);
        V_l(rows,cols) = randn(2*r,r);

    end

    % Recursive construction of the previous level.
    H_previous = random_hss(level-1, r);

    % Block diagonal component.
    D_l = diag_weight * speye(2*r*nb);

    % Store the four components.
    H = FourPartLens(U_l, H_previous, V_l, D_l, level);

end


%% ============================================================
% FourPartLens data structure
% =============================================================

function H = FourPartLens(U, Acore, V, D, level)

    H.U = U;
    H.Acore = Acore;
    H.V = V;
    H.D = D;
    H.level = level;

end
