%% Plotting the solution
%
% We have already plotted the solution of a series of repeat transects in a
% river bend, and focused on one particular transect for the
% post-processing.

%% Solution.plot_solution()
%
% Introduction of a Taylor-expanded model complicates the interpretation of the parameters solved on a mesh. These are not simply the flow velocities, but can now also represent e.g. the cross-sectional gradients.
% To facilitate plotting of this type of parameters, Solution has a wrapper
% of SigmaZetaMesh.plot():

sol.plot_solution()
%%
% This produces a full view of the solution vector. Every cell plotted
% represents an individual solution element as elements of the vector
% sol.p, which contains

numel(sol.p)
%%
% elements.

%% Using the grid-evaluated solution

%% Next
%
% => <decompose_solution.html Decompose the solution>
%