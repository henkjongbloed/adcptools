%% Investigating goodness-of-fit
%
% There are several empirical goodness-of-fit metrics for high-dimensional
% regression problems such as the one encountered in the ADCPTools. Because
% this is a bit more involved and falls outside the scope of the tutorial
% at the present state, only discuss a simple approach: k-fold cross
% validation.
%
% The solution object

sol

% contains the model matrix M, raw beam velocity data vector b and
% parameter vector p such that $b = Mp$ in the least-squares sense. The
% matrix M and vector p depend on the mesh geometry and the prescribed
% empirical model. Regularization of the problem has introduced a bias
% w.r.t the data in favour of an (hopefully) improved generalization
% ability to capture unseen data. Therefore, it makes sense to remove
% elements of b and rows of M, to see how robust the solution for p is and
% thus to test the generalization ability of the regularized least squares
% solution.

%% K-fold cross-validation
% You can test the generalization capability of the solution by calling
K = 10;

kcv = sol.cross_validate_0D(K)

%% Next
%
% For in-depth information on goodness-of-fit metrics in the context of the
% ADCPTools, see Jongbloed et al. 2025.
%
% => <evaluate_solution.html Evaluate and interpolate solution on a regular grid>
%