# ADCPtools

ADCPTools is a MATLAB toolbox for reading, inspecting, and analyzing Acoustic
Doppler Current Profiler (ADCP) data. It supports common ADCP workflows such
as coordinate transformations, bathymetry estimation, backscatter calculations, 
quality filtering, visualization, repeat-transect processing, and projecting / solving measurement data on a computational mesh.

View ADCPTools on MATLAB File Exchange, updated at each new release:

[![View adcptools on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://nl.mathworks.com/matlabcentral/fileexchange/115160-adcptools)

Alternatively, download ADCPTools from the GitHub repository (use the master branch).

## Supported data and workflows

- RDI, Nortek, and Sontek ADCP datasets
- Intended for vessel-mounted ADCP datasets, also applicable to moored ADCP data.
- Possibility to include and integrate salinity, sediment or other non-ADCP data 
- Instrument and Earth-coordinate transformations
- Navigation, heading, vertical and horizontal positioning
- Data-quality filters and diagnostic plots
- Acoustic backscatter calculations, suspended sediment calibration
- Bathymetry mapping
- Repeat-transect data processing
- Projecting / solving measurement data on a computational mesh
- Goodness-of-fit evaluation
- Post-processing

## Requirements

The ADCPTools package is written in MATLAB, and is tested on MATLAB R2021a or newer. Older MATLAB versions may or may not work.

## Project

ADCPTools is actively being developed at the Hydrology and Environmental Hydraulics 
group at Wageningen University.

See the publication in the Journal of Open Source Software (JOSS):

Contact info: dr. Henk Jongbloed and dr. Roeland van de Vijsel

## License

ADCPtools is distributed under the GNU General Public License, version 3. See
[COPYING.txt](COPYING.txt).

## Start here

New to the toolbox? Inspect the [getting-started guide](GETTING_STARTED.md).
