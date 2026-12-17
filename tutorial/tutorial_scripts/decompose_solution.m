%% Decomposing the solution
%
% To obtain physical insight into VM-ADCP data, a decomposition of the flow
% velocity is often performed. Such decomposition splits the measured flow
% velocity in temporally and spatially constant and varying parts. The
% ADCPTools has limited functionality to do this for scalar data on
% (time-varying) cross sections, such as the individual velocity components. 
% The decomposition is based on sigma-coordinates and is defined as in
% Jongbloed and Hoitink, 2027 (Journal of Physical Oceanography).
%
%% Defining the decomposition
%
% Suppose we are interested the distribution of along-channel flow and wish to 
% investigate the discharge, lateral and vertical variation.
% We can reuse the evaluation object constructed in a previous tutorial
% section. As we are interested in cross-section averaged quantities, we
% must define the evaluation grid as covering the whole cross-section.

X = ...

% The <matlab:doc('Decomposition') Decomposition> object can be created as

D = Decomposisiton...

%% Output
%
% See the documentation of <matlab:doc('Decomposition') Decomposition> for
% an overview of all the functions. The main uses are


% We see the discharge:


% The properly varying lateral and vertical profiles, as well as their
% correlations over the cross-section:


%% Next
%
% => <further_reading.html Further reading>
%