---
title: "ADCPTools: A MATLAB package for the analysis of Acoustic Doppler Current Profiler data"
tags:
  - MATLAB
  - geophysical fluid dynamics
  - complex flows
  - field surveys
  - data analysis
authors:
  - name: Henk Jongbloed
    orcid: 0000-0000-0000-0000
    corresponding: true
    equal-contrib: true
    affiliation: 1 # (Multiple affiliations must be quoted)
  - name: Bart Vermeulen
    equal-contrib: true # (This is how you can denote equal contributions between multiple authors)
    affiliation: 2
  - name: Karl Kästner
    affiliation: 3
  - name: Maximialano Sassi
    affiliation: 4
  - name: Shiyu Bao
    affiliation: 1
  - name: Lei Xu
    affiliation: 5
  - given-names: Daan
    dropping-particle: van
    surname: Keulen
    affiliation: 6
  - name: Iris Niesten
    affiliation: 7
  - name: Ton Hoitink
    affiliation: 1
  
affiliations:
 - name: Hydrology and Environmental Hydraulics, Wageningen University and Research, Wageningen, The Netherlands
   index: 1
   ror: 00hx57361
 - name: Chemin Neuf, Oosterhout, The Netherlands
   index: 2
 - name: Cottbus University, ...
   index: 3
 - name: Sassi
   index: 4
 - name: Lei institute, Beijing, People's Republic of China
   index: 5
 - name: Deltares, Delft, The Netherlands
   index: 6
 - name: Haskoning, Amersfoort, The Netherlands
   index: 7
date: 21 August 2026
bibliography: refs_josspaper.bib

# Optional fields for papers that are part of a joint submission.
# For example, submitting to a AAS journal too, see this blog post:
# https://blog.joss.theoj.org/2018/12/a-new-collaboration-with-aas-publishing
#
# If you are not making a joint submission you should remove these lines. REMOVED.
#

---

# Summary

`ADCPTools` is a MATLAB-based toolbox that was primarily developed by Bart Vermeulen since 2009 at Wageningen University and Research, The Netherlands. The Acoustic Doppler Current Profiler (ADCP) is the current state-of-the-art device to measure geophysical flows non-invasively. By sampling the water column acoustically, the flow velocity, bathymetry (bottom geometry) and suspended particle concentrations as well as related quantities can be monitored continuously in time and with great resolution in space. ADCPs generate large amounts of data, which need to be processed, analyzed and visualized adequately to yield an intelligible picture of the physical quantities of consideration. The ADCPTools package provides an unified toolbox for this workflow. Written in MATLAB, it is an object-oriented toolbox that provides full control of ADCP data analysis.

# State of the field

(Jongbloed)

Flow velocities in open waters are often estimated using moving‐boat Acoustic Doppler Current Profiler (ADCP) sensors. Regier (1982) pioneered the use of a vessel‐mounted ADCP in studies of open ocean horizontal circulation. Since then, ADCPs have gradually become the standard for flow measurements in small‐scale riverine, mesoscale estuarine or large‐scale ocean environments (Carrillo et al., 2005; Geyer & Signell, 1990; Gomis et al., 2001; Simpson et al., 1990). By collecting vertical profiles of flow velocity continuously from a moving boat, ADCPs allow to capture the dynamics of geophysical flows better than any other flow measurement device with limited intrusion of the flow velocity field.

(Vermeulen)
Acoustic Doppler current profilers (ADCPs) are the current standard for flow measurements in large-scale  open water environments [Dinehart and Burau, 2005b; Buschman et al., 2013; Sassi et al., 2013; Jamieson et al., 2011]. Current techniques to process ADCP data [Kim et al., 2009; Le Bot et al., 2011; Parsons et al., 2013] assume homogeneous flow between the measured radial components of velocity, often referred to as radial velocities (Figure 1a). This homogeneity assumption is often questionable [Marsden and Ingram, 2004], but, nevertheless, widely applied. We propose a technique to process vessel-mounted ADCP data that reduces the volume in which the flow is considered homogeneous. This volume is reduced by abandoning the standard procedure of combining inclined ADCP beams that measure simultaneously. Instead, we combine radial velocities based on their position within a predefined mesh (Figures 1a and 1b). The combination of several radial velocities leads to one, best fitting velocity, estimated with a least squares method. The velocity achieved by this approach can differ up to 40% from that obtained with the conventional approach.  ADCPs do not directly measure the Cartesian components of a velocity vector. The velocity vector can only be reconstructed by combining several radial velocities. This necessarily leads to the common assumption of a homogeneous flow between the measuring locations of the radial velocities. The set of radial velocities that leads to a flow velocity estimate directly determines the extent over which the flow is assumed homogeneous.  At present, vessel-mounted ADCP data processing techniques typically solve for the velocity based on—generally three to four—radial velocity components. These radial velocity measurements originate from the three or four available acoustic beams and are collected during one measuring cycle, and at one specific depth [Marsden and Ingram, 2004; Kawanisi, 2004; Kim et al., 2009; Le Bot et al., 2011; Parsons et al., 2013; Tokyay et al., 2009; Muste et al., 2010; Nystrom et al., 2007; Gargett, 1994]. Since acoustic beams diverge with distance from the ADCP, the distance among the measured radial velocities increases when moving away from the ADCP (Figure 1a). This results in an increase of the volume in which the flow is assumed homogeneous. Although this homogeneity assumption is widely applied, it is likely to fail.



# Alternative software packages
There are several software packages to analyze ADCP data, serving slightly different purposes as compared to the ADCPTools. First, commercial ADCP manufacturers provide software to visualize data (retreived using their specific products) in a user-friendly manner. Manufacturers and their software products include
- Nortek with their Signature ADCP product line, with associated SignatureViewer and Ocean Contour software, and the ADCP planning software Nortek VM;
- Teledyne RD Instruments, producing various ADCP products and associated software products, such as the Teledyne Velocity software, based upon older products as WinSC, WinADCP, WinRiver, and ADCP planning and programming software such as VmDas and PlanADCP;
- Xylem-Sontek, with their ADCP product line and RSQ and RiverSurveyor software products;
- HaiYing Marine with their RIV ADCP product line and IOARiver processing software;
- Rowe Technologies, with their various ADCP products and Pulse software suite;
- LinkQuest, with their FlowQuest Studio ADCP processing software;
- Sonardyne with their Origin ADCP line and Edge processing software;
- Frankstar technology group, with their RIV ADCP product line.
- China Sonar

Various open source ADCP processing sowtware products exist as well: (cite jesse cusack - ocean data tools)
- Velocity Mapping Toolbox (VMT) [@parsons_velocity_2013] - A MATLAB-based tool equipped with a GUI for processing and visualizing ADCP data collected along river transects. It is widely used to explore 3D fluid motion and secondary flows, and it can export data directly to ArcGIS, Tecplot, and Google Earth. - also cite Mathworks webpage, Analyzing and Visualizing Flows in Rivers and Lakes with MATLAB.
By Paul Fricker, MathWorks
- MHKiT Marine and Hydrokinetic Toolkit - : Available in both Python and MATLAB, this toolkit is designed for the marine renewable energy community. It incorporates a DOLfYN module specifically to ingest and analyze ADV and ADCP data alongside other resource assessment and device load metrics.
- OSADCP - Developed by the Helmholtz Association, this toolbox focuses specifically on vessel-mounted ADCPs (VMADCPs). It converts, cleans, and calibrates deep-water binary measurements collected by Teledyne RDI Ocean Surveyor instruments.
- ADCPTool - A post-processing framework geared toward two- and three-dimensional flow patterns in free surface flows. It provides functions for outlier detection, velocity extrapolation near the surface and bottom, shear stress estimation, and depth-averaged velocity computation.
- CODAS (https://currents.soest.hawaii.edu/docs/adcp_doc/codas_setup/index.html) - See usage case by Sebastian Menze on GithUb


- pyadps: Developed primarily for moored ADCP deployments that lack GPS navigation. It reads Teledyne RDI PD0 format files, applies a six-step quality control pipeline, exports to NetCDF, and features a Streamlit-based web interface for users without programming experience.
- FREEFORM-ADCP
- Echopype (ADCP secondary purpose)
- oce (an R package)
- DOLfYN - A high-level, object-oriented library for reading, cleaning, and processing oceanographic velocity measurements from both ADCPs and ADVs. It natively supports binary data files from Nortek and Teledyne RDI.
- ocean-tools (RDI and NORTEK, not maintained it seems)
- LADCP software (Thurnherr)
- RDADCP software (Rich Pawlowicz)
- mixingsoftware ADCP software - Oregon state
- ADCPy (Marinna Martini - not maintained)
- Modscripps Veloseraptor - Gunnar Voet (Scripps institute of oceanoprr) - python
- QRev (USGS): A Python-based application developed by the U.S. Geological Survey for computing discharge from moving-boat ADCP measurements. It automates filtering and quality checking for Teledyne RDI and SonTek instruments, provides uncertainty assessments, and features a tablet-friendly graphical user interface.
- Missing-Link (Adler et al. - very old) - BFG Germany, now called AGILA (see Eltner et al., recent)
- OOI (Working with ADCP data - Knuth, Garzio, Rutgers OOI) - very basic ADCP NETCdf processing

- Currently under development - Tuhin et al.
- Cusi et al. - OceanServer Iver2 AUV 3D water currents processing tool, developed in Python 2.7

- Software used for specific scientific publications (Guerra dn Thomson)

See also: https://github.com/jessecusack/ocean_data_tools

(see https://mbhgeosphere.com/leading-adcp-models-and-brands/)


# Statement of need

With the aim to build a self-contained toolbox for a fully flexible workflow of loading, inspecting, filtering, manipulating, visualizing and analyzing ADCP (and related) data, the `ADCPTools` package is set up such that all data and functions are fully transparent to the user. Moreover, the toolbox can handle and unify data sets obtained from ADCPs from different manufacturers.

# Physical background

Here, include the basic working principle of ADCPs and how they work and retrieve physical variables

# Software design

The `ADCPTools` design philosophy is based around transparency and flexibility. All imported data and implementation details of the MATLAB classes and objects in the toolbox are open to the user inspect and to (locally) modify. This fulfills an academic need, where flexibility is often valued over ease-of-use, as opposed to the more commercially oriented software. Whenever appropriate, the toolbox is implemented in an object-oriented manner. 

In the following, we focus on the processing of vessel-mounted ADCP flow velocity data. The core class of the toolbox is `ADCP.m`, which is subclassed by, among other classes, `VMADCP.m`, with VM representing `vessel-mounted'. During the script-based data processing, the base VMADCP.m class is modified and supplied with various properties, describing the specificities of the underlying data set. These include positional information gained from GPS or bottom-tracking (in the horizontal plane), vertical positioning (e.g. gained from external water level data, in case of tidally influenced target systems), and coordinate system information. Subsequently, the ADCP data are used to infer a bathymetric profile, via LOESS interpolation (cite). This specifies the geometry of the problem.

Next, the data set can optionally be split and manually filtered based on various criteria, such as horizontal positioning. In case of (repeat transect processing - split_repeat_transects)

Subsequently, a defining characteristic of the ADCPTOOLS is the following.

Finally, post-processing and visualization.


# Showcases
Visualizing bathymetry

Flow in a river bend

Estimation of tidal constituents

Backscatter and SSC

The code to generate these figures is contained in the 'Examples' folder.

# Research impact statement

The scripts eventually leading up to the present version of the ADCPTools have been developed over the last two decades and have led to various publications. (see nortek_talk on Zotero).

[@hoitink_continuous_2009]
[@sassi_discharge_2013]
[@vermeulen_coupled_2011]
[@buschman_suspended_2012]
[@sassi_impact_2012]
[@sassi_quantified_2013]
[@vermeulen_use_2013]
[@vermeulen_improved_2014]
[@vermeulen_flow_2015]
[@kastner_prerequisites_2018]
[@moradi_evaluation_2019]
[@zomer_rapidly_2021]
[@boon_detection_2023]
[@de_lange_migrating_2024]
[@niesten_ebbdominant_2024]
[@xu_unsteady_2024]
[@zomer_evidence_2024]
[@jongbloed_physics_2025]

# AI usage disclosure

No generative AI tools were used in the development of this software, the writing
of this manuscript, or the preparation of supporting materials.

# Acknowledgements

We acknowledge contributions from various students: Ariane van de Pas and Joris Jungblut.

# References

[@parsons_velocity_2013]