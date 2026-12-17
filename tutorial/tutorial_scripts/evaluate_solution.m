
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
% a temporal discretization.

% The grid is stored in the struct X

%% Evaluating the solution
% Lastly, the function Solution.evaluate is used as a wrapper for
% DataModel.get_data to obtain the flow velocity data at the query points
% contained in X.

% The local water depth is obtained from


% This allows for plotting the solution using e.g. contourf



%% Next
%
% => <plot_solution.html Plotting the solution>
%