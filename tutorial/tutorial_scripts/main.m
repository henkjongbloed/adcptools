%% ADCPTools Tutorial
%
%% Introduction
%
% The ADCPTools package helps to process ADCP data. This tutorial is aimed at
% demonstrating the processing of vessel-mounted ADCP (VMADCP) repeat transect data.
% Other types of datasets (e.g. sediment concentration estimation from
% backscatter data, or CTD salinity data)
% are briefly commented upon at the end of the tutorial.
%
% The material of the tutorials is also contained in the |./tutorial/example_scripts| folder,
% containing a number of ready-to-use .m scripts.
%
% In case of functions, clicking on hyperlinks in this tutorial uses the
% MATLAB doc function to generate documentation of the functions. This only
% works within the Matlab HTML viewer.
% In case of html tutorial chapters
%
% Processing of data consists of a number of steps, detailed in the
% following.
%
%% ADCPTools workflow
%
% *Preprocessing*
%
% * <pre_processing.html Preprocessing> 
% * <reading_data.html Reading in the data> 
% * <initial_inspection.html Initial inspection and quality control>
% * <vertical_positioning.html Vertical Positioning of the VM-ADCP>
% * <horizontal_positioning.html Horizontal Positioning of the VM-ADCP>
%
% *Processing*
%
% * <repeat_transect_processing.html Repeat transect processing>
% * <data_selection.html Data selection and filtering>
% * <bathymetry_loess.html Bathymetry generation>
% * <cross_section.html Defining a local coordinate system>
% * <mesh_construction.html Mesh construction>
% * <timebased_solving.html Time-based solving procedure>
% * <empirical_model.html Location-based solving procedure: Empirical model>
% * <apply_regularization.html Location-based solving procedure: Regularization>

%
% *Postprocessing*
%
% * <post_processing.html Post-processing>
% * <goodness_of_fit.html Investigating goodness-of-fit>
% * <evaluate_solution.html Evaluate and interpolate solution on a regular grid>
% * <decompose_solution.html Cross-sectionally decompose the solution>
% * <plot_solution.html Plotting the solution>
% * <further_reading.html Further reading and other applications>
%
%% Next
%
% => <pre_processing.html Preprocessing> 