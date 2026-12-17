%% Investigating goodness-of-fit
%
% There are several empirical goodness-of-fit metrics for high-dimensional
% regression problems such as the one encountered in the ADCPTools. Because
% this is a bit more involved and falls outside the scope of the tutorial
% at the present state, only discuss a simple approach: K-fold cross
% validation (see 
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

profile on
K = 3;

kcv = sol.cross_validate_0D(K)

% The generalization error is an aggregate metric of how well the solution
% captures unseen data, i.e. data that were not used to obtain the solution
% vector sol.p. In general, the lower the better.

%% The influence of regularization parameters
% We can also observe the influence of the regularization parameters on the
% solution in terms of the generalization error. To this end, we may run
% and plot it as follows:

[kcv_1D, kcv_reg_pars] = sol.cross_validate_1D(3, 1e-4, 1e4, 50);

% This line essentially repeats the previous analysis, while varying the
% underlying regularization parameters. Identifying a minimum in the
% generalization error metric can be used to find a suitable set of
% regularization parameters, such that both over- and underfitting problems
% are mitigated.

profile viewer

figure;
semilogx(kcv_reg_pars, kcv_1D)
xlabel('reg par'); ylabel('generalization error')

% It appears that we have chosen our regularization weights too large (if we aim to obtain a minimal generalization error); it
% would be better to set it at 0.1.




% Two-dimensional approaches exist as well.

%% Next
%
% For in-depth information on goodness-of-fit metrics in the context of the
% ADCPTools, see Jongbloed et al. 2025.
%
% => <evaluate_solution.html Evaluate and interpolate solution on a regular grid>
%