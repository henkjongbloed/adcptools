# ADCPtools examples

These examples are designed to run from any checkout location. They derive
the toolbox and sample-data paths relative to the example file rather than
using paths specific to an individual computer.

| Example | Purpose | Data |
| --- | --- | --- |
| `quick_start_vmadcp.m` | Read, construct, and inspect an RDI vessel-mounted ADCP dataset | Bundled Muara Muntai Bend deployment |
| `02_read_rdi_deployment.m` | Read an RDI deployment using a portable configuration block | Bundled data by default; replaceable with own data |
| `03_quality_check.m` | Inspect orientation, velocity, and backscatter before processing | Bundled Muara Muntai Bend deployment |
| `04_configure_vertical_position.m` | Configure transducer depth and a vertical datum | Bundled Muara Muntai Bend deployment |
| `05_select_repeat_transect.m` | Interactively select a cross-section and inspect bathymetry | Bundled Muara Muntai Bend deployment |

Run an example from MATLAB with:

```matlab
run('examples/quick_start_vmadcp.m')
```

For a fuller explanation of each analysis step, use the MATLAB help opened by
`open_adcptools_documentation`.

## Post-processing API

Generic result evaluation and decomposition lives in the `+postprocessing`
package. Start with `postprocessing.Analysis.makeGrid` and
`postprocessing.Analysis.evaluate`. The package deliberately excludes
project-specific readers, publication figures, and hard-coded coordinate
systems.
