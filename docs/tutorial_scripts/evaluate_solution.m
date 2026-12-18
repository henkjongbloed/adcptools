
%% Evaluating the solution
% 
% The solution procedure of the ADCPTools is based on a mesh with hexagonal
% cells, the <matlab:doc('SigmaZetaMesh') SigmaZetaMesh>. Sometimes, it may
% be beneficial to evaluate the obtained solution at point, a regular grid
% or a point cloud. This may in turn be used to compute averages or
% residual quantities. 
%
%% Creating a regular grid
%
% We begin by creating a regular grid. Since the riverine solution is
% time-independent (because of our defined empirical model), we do not need
% a temporal discretization, and can simply set it to one value (using
% MATLAB's datenum)
%
% The regular grid is a struct X with coordinate fields, using MATLAB's ndgrid. Since the toolbox
% (and later the decomposition procedure) works on the basis of sigma
% coordinates, this is what we define:

t = datenum(mean(sol.solver.adcp.time)); % does not matter
%%
% The lateral and vertical coordinates range between the two outer ends of
% the mesh, and by definition between 0 and 1, respectively. We choose a
% resolution of 100 in the lateral and 10 in the vertical.

y = linspace(min(sol.solver.mesh.n_left)+.5,...
    max(sol.solver.mesh.n_right)-.5,...
    100);
sig = linspace(0, 1, 10);

[T, Y, Sig] = ndgrid(t, y, sig);

X.t = t; X.y = y; X.sig = sig;
X.T = T; X.Y = Y; X.Sig = Sig;
%%
% The grid is stored in the struct X.

%% Evaluating the solutioned
% Lastly, the function Solution.evaluate is used as a wrapper for
% DataModel.get_data to obtain the flow velocity data at the query points
% contained in X.

U = sol.evaluate(1, T = X.T(:), N = X.Y(:), Sig = X.Sig(:), extrapolate=true);
%%
% We now store the components of the 3D velocity field (spanned by
% coordinates in X) in a 3-element cell array, having the same
% dimensionality as the evaluation grid (X.T, X.Y, X.Sig).
%
for d = 1:size(U,2) % components of the 3D velocity
    U_comp{d} = reshape(squeeze(U(:, d, 1)), size(X.T));
end
%%
% The local water depth H, waterlevel Wl and bed elevation (based on the query points in X) are obtained from

[H, Wl, Zb] = sol.get_depth(X);


%% Next
%
% => <plot_solution.html Plotting the solution>
%