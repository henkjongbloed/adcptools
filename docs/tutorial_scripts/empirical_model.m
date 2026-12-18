%% Defining an empirical model
%
% Bulk processing of all repeat transects combined is made possible by the
% <matlab:doc('matlab.mixin.Heterogeneous') HeterogeneousArray> class of
% MATLAB. This enables
% processing of multiple repeat transects and data sets using simple
% high-level code. Consult the ADCPTools
% <matlab:doc('helpers.ArraySupport') ArraySupport> class for more
% information.
%
% In principle, bulk processing can also be applied to location-based
% solving, regularization and post-processing.
%
% To focus our attention however, we now choose one of the seven repeat transects
% and perform a spatial Taylor expansion of the solution to accommodate for
% spatial variation of the flow field within the computation mesh cells.

rt_idx = 3;
ef_ = ef(rt_idx);
xs_ = xs(rt_idx);
B_ = B(rt_idx);
mesh_ = mesh(rt_idx);
%%
% This extracts the information needed to analyze only repeat transect
% rt_idx.

%% Defining the empirical model
%
% By 'model', we mean a set of number to be estimated within each mesh
% cell, expected to describe of shed light on the dynamics.
%
% The simplest model is simply to estimate three 'parameters' within each
% mesh cell: the Cartesian local flow velocity components u,v,w. This is
% done by default, when calling a solver without explicitly supplying it
% with an empirical model:

solver(rt_idx).model
%%
% Alternatively, one can estimate both the spatially constant parts and the
% linearly varying parts of the local flow velocity within each mesh cell.
% This has the added advantage of allowing to compute the divergence $\nabla\cdot u$ of the
% local flow velocity field directly, which by mass conservation should
% vanish.

model_ = TaylorVelocityModel(s_order = [1 1 1], n_order = [1,1,1], z_order = [1,1,1]);
%%
% The above line dictates that every component of the local flow velocity is
% expanded to first order in space. Within each cell, this results in 12
% rather than only 3 unknowns:

sum(solver(rt_idx).model.npars)

sum(model_.npars)

%% Setting up the solver
%
% We set up the location based solver as follows:

solver_ = LocationBasedVelocitySolver(mmbend, mesh_, B_, xs_, ef_, model_);
%%
% solver_ is thus supplied with the TaylorVelocityModel:

solver_.model
%%
% We give the model specification as an input to the solver. The relevant
% matrices are only assembled when needed.

%% Solving
%
vel_ = solver_.get_velocity;
vel_sn_ = solver_.rotate_to_xs(vel_);
mesh_.plot(vel_sn_)
colorbar; xlabel('y'); ylabel('z'); title('LocationBased, 1st-order space')

%%
% Comparing to a LocationBasedVelocitySolver without Taylor expansion:

solver__ = LocationBasedVelocitySolver(mmbend, mesh_, B_, xs_, ef_);
vel__ = solver__.get_velocity;
vel_sn__ = solver_.rotate_to_xs(vel__);
mesh_.plot(vel_sn__)
colorbar; xlabel('y'); ylabel('z'); title('LocationBased, 0th-order space')
%%
% Whereas the Taylor expansion may yield a smoother spatial flow pattern,
% at the bed it seems the solution method produces erroneous results. We
% may also compare to the time-based processing as visualized before

mesh(rt_idx).plot(vel_sn{rt_idx})
colorbar; xlabel('y'); ylabel('z'); title('TimeBased, 0th-order space')
%%
% Clearly, the near-bed problems are related to the location-based approach
% rather than the prescription of linearly varying flow velocities within
% each mesh cell.

%% Next
%
% => <regularized_locationbased_solving.html Regularized location-based solving>
%