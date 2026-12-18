%% Regularization of the inverse problem
%
% To mitigate some of the problems related to the outliers discussed in the
% previous section, we will
% explicitly include a regularization procedure in the following section of
% this Tutorial.  This approach stems from ill-posed inverse problems,
% which may also be the case in ADCP data processing. This can e.g. be due to data
% sparsity in space or time.
% 
% Regularization also allows for a flexibility by weakly constraining the
% problem to satisfy e.g. smoothness requirements. 
%
% Under the hood, ADCPTools solves a linear least squares problem by
% minimizing a sum of squared residuals. The idea of regularization is to
% add penalty terms to the minimization functional. For more information,
% see the reference Jongbloed et al. (2025).
%
%% Constructing the regularization object
%
% The regularization matrices are obtained by the following line. Still, we
% will only focus on one particular repeat transect indexed by rt_idx.
%
% First, we define a default <matlab:doc('SolverOptions'), SolverOptions>
% object, containing technical solution algorithm parameters.

opts = SolverOptions();
%%
% The recipe for building the regularization matrices (only assembled upon
% solving) is th following:

regs = regularization.Velocity.get_all_regs(mmbend, mesh_, B_, xs_, model_, opts);

%%
% The regularization matrices are multiplied by weights, determining their
% relative importance in influencing the solution to be obtained. Here, we
% test three values, and weigh each constraint equally.
%
% The regularization constraints are normalized, such that the terms in the
% equations they encode are of comparable magnitude to the regression
% equations describing the data. Hence, taking a weight equal to unity
% places as much weight on the constraints as on the data.
%
% The influence of the weights on the solution is not a priori known. Only
% the limits of the weights approaching either 0 or $\infty$ can be
% intuitively imagined.

lc = 1; % Bulk regularization parameter 

regs(1).weight =  lc;
regs(2).weight =  lc;
regs(3).weight =  lc;
regs(4).weight =  lc;
regs(5).weight =  lc;

%% Solving
%
% We now overwrite the default empty regularization object by the newly
% constructed one:

solver_ = LocationBasedVelocitySolver(mmbend, mesh_, B_, xs_, ef_, model_, 'NoExpand', regs);

sol = solver_.get_solution;

%% Plotting
% Plotting the solution as before:

vel_sn_reg = solver_.rotate_to_xs(sol.pars(:,[1, 5, 9]));
%%
% (the indices appearing in the above are explained in the post processing
% part of this tutorial)

figure;
mesh_.plot(vel_sn_reg)
colorbar; xlabel('y'); ylabel('z'); title('LocationBased, lc = 1')
%%
% We observe a close agreement with the TimeBasedVelocitySolver approach
% before. Letting lc = 0, we can redo the solving:

lc = 0;

solver_.regularization(1).weight =  lc;
solver_.regularization(2).weight =  lc;
solver_.regularization(3).weight =  lc;
solver_.regularization(4).weight =  lc;
solver_.regularization(5).weight =  lc;

sol = solver_.get_solution;

%% Plotting
% Plotting the solution as before:

vel_sn_reg = solver_.rotate_to_xs(sol.pars(:,[1, 5, 9]));

mesh_.plot(vel_sn_reg)
colorbar; xlabel('y'); ylabel('z'); title('LocationBased, lc = 0')
%%
% We can also set the weights to a large value. Letting lc = 10000, we can redo the solving:
%

lc = 1e4;

solver_.regularization(1).weight =  lc;
solver_.regularization(2).weight =  lc;
solver_.regularization(3).weight =  lc;
solver_.regularization(4).weight =  lc;
solver_.regularization(5).weight =  lc;

sol = solver_.get_solution;
vel_sn_reg = solver_.rotate_to_xs(sol.pars(:,[1, 5, 9]));

mesh_.plot(vel_sn_reg)
colorbar; xlabel('y'); ylabel('z'); title('LocationBased, lc = 10000')

%%
% This begs the question as to which weights we should choose to obtain a
% meaningful solution. This is discussed in the following.
%
% For now, we will proceed with the solution as being obtained with
% regularization weights equal to unity:

lc = 1; % Bulk regularization parameter 

regs(1).weight =  lc;
regs(2).weight =  lc;
regs(3).weight =  lc;
regs(4).weight =  lc;
regs(5).weight =  lc;

sol = solver_.get_solution;
%%
% Inspecting the above, we recognize over-regularization or underfitting
% from the case of 10000, the same plot as the previous section with
% weights set to 0, and some inbetween, seemingly 'good' solution for
% weights set to one.
%% Next
%
% <post_processing.html Postprocessing the solution>
%