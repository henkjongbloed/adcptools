# Getting started with ADCPtools

Clone or download the repository, then add its root directory to the MATLAB
path, or set the MATLAB current working directory to that of the ADCPTools. 
Run the following from the MATLAB Command Window, replacing the example
path with the location of your checkout:

```matlab
cd 'your_local_path_to_adcptools'
start_adcptools
```

This adds the ADCPTools and all its subfolders to the MATLAB path.

Three sources of information exist to get you familiar with the software

- Tutorial
- Examples
- Documentation


## Tutorial

In MATLAB, open and run:

```matlab
open_adcptools_tutorial
```

This opens the MATLAB HTML viewer, enabling the user to process ADCP data gathered in the Mahakam River bend. 
The tutorial was made using MATLAB 2026a, and from experience we know that older versions tend to open the default browser upon running the tutorial.

## Examples

In the ./tutorial/example_scripts folder, four examples are provided. You can modify the examples to create your own scripts.

The examples can also be viewed in HTML format, just as the tutorial. To do this, run

```matlab
open_adcptools_examples
```

## Documentation

Any high-level function or class in the ADCPTools has a docstring attached to it, as form of documentation. 
MATLAB's standard help and doc functions can thus be called on them.
Furthermore, the dependency of the various functions and classes can be inspected by running

```matlab
open_adcptools_docs
```

This opens the documentation of the toolbox, generated using the M2HTML package.

## Use your own data

The scripts in the tutorial and example folders can be copied and modified to create your own processing script.
To do this, you can create a working directory (not in the ADCPTools folder).

Each data set brings its own challenges. Be sure to pay attention to:

- Which type of ADCP was used?
- What is the data horizontal coordinate system?
- In case of vessel-mounted ADCPs, were GPS sensors simultaneously employed? Did the ADCP have an internal or external compass? Can bottom tracking be used to infer the horizontal position?
- Does the vertical coordinate correspond between (measured) water level and the ADCP data? (more relevant in tidal data sets)
- Do the data quality plots make sense? (see VMADCP.plot_all())
- Does the Bathymetry object show a single-valued, smoothly varying bathymetry?
- When projecting / solving data on the mesh, is the problem well-behaved and is the solved velocity comparable to the figures gained from VMADCP.plot_velocity()?
- When projecting / solving data on the mesh, do the chosen regularization weights help preventing both under- and overfitting?