%% Example 5: select a repeat transect and inspect its bathymetry
% This is intentionally interactive: define a polygon around each selected
% cross-section, verify the positive flow direction, and then inspect the fit.

exampleDirectory = fileparts(mfilename('fullpath'));
toolboxRoot = fileparts(exampleDirectory);
addpath(toolboxRoot)
dataDirectory = fullfile(toolboxRoot, 'doc', 'sample_data', ...
    'rdi_muara_muntai_bend');

rawDeployment = rdi.readDeployment('trans', dataDirectory);
adcp = rdi.VMADCP(rawDeployment);

[ensembleFilter, crossSection] = cross_section_selector(adcp);
bathymetry = BathymetryScatteredPoints(adcp, ensembleFilter);

% Start conservatively and inspect residuals before changing this value.
bathymetry.interpolator.span = 0.01;
figure('Name', 'Bathymetry model')
bathymetry.plot
figure('Name', 'Bathymetry residuals')
bathymetry.plot_residuals

% ensembleFilter and crossSection are the inputs for mesh generation and
% velocity solving. Save them in a project-specific results folder if needed.
