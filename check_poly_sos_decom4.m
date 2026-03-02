% =========================================================================
% Minimal n=3 Convexity Verification and Rational Block Extraction
% =========================================================================
clear; clc;

% 1. Define Spatial Variables (x1..x3 represent x, x4..x6 represent y)
sdpvar x1 x2 x3 x4 x5 x6
x_vars = [x1, x2, x3, x4, x5, x6];

% 2. The Separable Base
f_sep = x1^4 + x2^4 + x3^4 + x4^4 + x5^4 + x6^4;

% 3. The Expanded Minimal Cyclic Biquadratic Block (a=0, b=2, c=2)
B_star = 2 * (x1^2*x4^2 + x2^2*x5^2 + x3^2*x6^2) ...
       - 2 * (x1^2*x4*x5 + x2^2*x5*x6 + x3^2*x6*x4) ...
       - 2 * (x1*x2*x4^2 + x2*x3*x5^2 + x3*x1*x6^2) ...
       + 3 * (x1^2*x5^2 + x2^2*x6^2 + x3^2*x4^2) ...
       + 3 * (x2^2*x4^2 + x3^2*x5^2 + x1^2*x6^2);

% Target Polynomial (Gamma = 0.1)
f = f_sep + 0.1 * B_star;

% 4. Compute the Hessian matrix
H = hessian(f, x_vars);

% 5. Define Perturbation Variables (y1..y6 represent the direction vector z)
sdpvar y1 y2 y3 y4 y5 y6;
y_vars = [y1; y2; y3; y4; y5; y6];

% Compute the Hessian quadratic form (z^T H z)
quadratic_form = y_vars' * H * y_vars;

% Compute the SOS condition for convexity using the spatial multiplier
squared_norm = x1^2 + x2^2 + x3^2 + x4^2 + x5^2 + x6^2;
convexity_condition = squared_norm * quadratic_form;

% 6. Set up the SOS problem
% Note: We use default settings here so YALMIP is ALLOWED to exploit symmetry
options = sdpsettings('solver', 'mosek', 'verbose', 1);
F = sos(convexity_condition);

disp('Solving the Sum of Squares program...');
% We must capture sol, v (the basis vectors), and Q (the Gram matrices)
[sol, v, Q] = solvesos(F, [], options);

if sol.problem == 0
    fprintf('\n----------------------------------------------\n');
    fprintf('RESULT: The polynomial is a Sum of Squares (SOS).\n');
    fprintf('----------------------------------------------\n');
    
    % 1. Extract the single recombined numerical matrix and basis
    Q_num = value(Q{1});
    v_basis = v{1};
    
    % 2. Clean numerical noise to reveal the true block sparsity
    tol = 1e-6;
    Q_num(abs(Q_num) < tol) = 0;
    
    % 3. Build an adjacency matrix to find independent blocks
    % Two monomials are connected if their matrix entry is non-zero
    A = (abs(Q_num) > 0);
    
    % 4. Use MATLAB's graph network to find the isolated blocks
    % This will cleanly un-shuffle the 286x286 matrix into the 4 sub-matrices
    G = graph(A);
    bins = conncomp(G);
    num_extracted_blocks = max(bins);
    
    fprintf('SUCCESS! Extracted %d independent Gram matrices.\n\n', num_extracted_blocks);
    
    % Turn on Diary to save this massive output to a text file!
    diary('The_4_Rational_Matrices.txt');
    
    for k = 1:num_extracted_blocks
        % Get the indices for this specific block
        idx = find(bins == k);
        
        % Extract the exact sub-matrix and sub-basis
        Q_block_num = Q_num(idx, idx);
        z_block = v_basis(idx);
        
        % Convert ONLY this block to exact Rational Fractions
        Q_block_rat = sym(Q_block_num, 'r');
        
        fprintf('================ BLOCK %d (Size: %d x %d) ================\n', k, length(idx), length(idx));
        
        fprintf('Basis Vector z_%d:\n', k);
        sdisplay(z_block');
        
        fprintf('\nRational Gram Matrix Q_%d:\n', k);
        disp(Q_block_rat);
        
        fprintf('==========================================================\n\n');
    end
    
    diary off;
    disp('The matrices have been saved to The_4_Rational_Matrices.txt');
else
    disp('Solver failed.');
end