# passage

Python analysis code for the **JWST PASSAGE** survey (Parallel Application of Slitless Spectroscopy to Analyse Galaxy Evolution), a JWST/NIRISS wide-field slitless spectroscopy (WFSS) pure-parallel programme. The repository covers the whole path from grism data to science plots. It reduces raw NIRISS data with `grizli` and runs the PASSAGE pipeline. It extracts 1D spectra and 2D emission-line maps, and turns those maps into spatially resolved diagnostics: line ratios, BPT/AGN diagnostics, dust, SFR, metallicity and metallicity gradients. It fits SEDs with BAGPIPES to get stellar masses. It also stacks emission-line maps in bins of stellar mass and SFR, and makes publication figures. Some scripts work on related datasets: GLASS-NIRISS, COSMOS2020/COSMOS-Web, JADES NIRSpec and IFU cubes.

**Author:** Ayan Acharyya

This is research code written for one person's workflow. Many defaults (data directories, external-drive mount points) point to the author's machine and will need changing before the code runs elsewhere (see [Setup and directory layout](#setup-and-directory-layout)).

---

## Contents

- [Requirements](#requirements)
- [Setup and directory layout](#setup-and-directory-layout)
- [Repository structure](#repository-structure)
- [Scripts](#scripts)
- [Command-line options (`util.parse_args`)](#command-line-options-utilparse_args)
- [Usage examples](#usage-examples)
- [Notes](#notes)

---

## Requirements

The code is Python 3. Most scripts begin with `from header import *` and `from util import *`. `header.py` imports every dependency at once, so **every package imported in `header.py` must be installed, even for scripts that do not use it.**

**Standard scientific stack**

- `numpy`, `scipy`, `pandas`, `matplotlib`, `seaborn`, `scikit-learn`, `scikit-image`, `statsmodels`, `h5py`, `tqdm`, `Pillow`
- `astropy`, `astroquery`, `reproject`, `regions`
- `uncertainties`, `emcee`, `corner`, `pingouin`
- `plotly`, `datashader`, `mplcyberpunk`, `venn`, `PyMuPDF` (imported as `fitz`), `requests`, `beautifulsoup4`

**Specialised astronomy packages**

| Package | Used for |
|---|---|
| [`grizli`](https://github.com/gbrammer/grizli) | Grism data reduction, beam and spectrum extraction, `.full.fits` products |
| `drizzlepac` | Drizzling (also used in the PSF-matching code) |
| `mastquery` | MAST queries for footprints and data |
| [`bagpipes`](https://bagpipes.readthedocs.io) | SED fitting / stellar masses |
| [`NebulaBayes`](https://github.com/ADThomas-astro/NebulaBayes) | Bayesian metallicity / ionisation-parameter estimation from emission lines |
| `vorbin` | Voronoi binning of 2D maps |
| `webbpsf` / `stpsf` | JWST PSF models |
| `lenstronomy` | Light-profile modelling |

**Optional, needed only by particular scripts**

| Package | Script(s) |
|---|---|
| `passagepipe` (Vihang's PASSAGE pipeline) | `run_passagepipe.py` |
| `niriss_tools` | Some functions in `util.py` (imported locally where needed) |
| `pypher` (command-line tool) | `compute_psf_matched_maps.py` (PSF-matching kernels) |
| `google-api-python-client`, `google-auth-oauthlib` | `make_combined_animation_from_gdrive.py` |
| `imageio` | `make_diagnostic_maps.py` |
| `hdbscan` | `make_shaded_histograms.py` |
| `cmcrameri`, `astrocolour` | `hst_prop_plots_pjw.py` |

The header of `compute_psf_matched_maps.py` says to run it in a separate Python 3.12 conda environment (`pyt312`).

---

## Setup and directory layout

Most scripts get their paths from `util.parse_args()`:

1. `--system` chooses the root data directory:
   - `local` → `~/Work/astro/passage` (author's local path)
   - `hd` (default) → an external hard drive under `/Volumes/Elements/...`
   - `ssd` → an external SSD under `/Volumes/Ayan_SSD/...`
   - `gdrive` → a Google Drive for Desktop folder

   If `hd` or `ssd` is chosen and the drive is not mounted, the code falls back to `local`. **Edit these paths in `util.parse_args()` to match your own machine.**
2. If `--input_dir` / `--output_dir` are not given, they default to `<root>/passage_data/` and `<root>/passage_output/`, or `glass_data/` / `glass_output/` when the field name contains `glass`.
3. The data-reduction version (`--drv`, default `v1.0`) is appended to both directories, e.g. `<root>/passage_data/v1.0/`. For GLASS fields, `--glass_version` is used in its place.
4. `catalogs/` and `plots/` subdirectories are created inside the output directory automatically.
5. If `--filters` is not given, the filters for each field are read from the PASSAGE observation spreadsheet: `<root>/passage_data/<drv>/JWST PASSAGE Cycle 1 - Cy1 Executed.csv`.
6. `--code_dir` (default: the author's checkout path) and `--mappings_dir` (MAPPINGS photoionisation-model grids) should also be set for your machine.

Field names are normalised, so `--field Par28` becomes `Par028`. Several fields can be passed as a comma-separated list, and `--id` takes comma-separated object IDs. `--line_list all` expands to a default set of rest-optical and near-IR lines (see `rest_wave_dict` in `header.py`).

`header.py` also holds global constants used throughout: rest-frame wavelengths of emission lines, NIRISS filter wavelength ranges, the PASSAGE fields that overlap COSMOS, the fields observed at two position angles, and the cosmology (`FlatLambdaCDM(H0=69.5, Om0=0.285, Ob0=0.0461)`).

`make_combined_animation_from_gdrive.py` downloads data with the Google Drive API. It needs an OAuth client-secrets file named `credentials.json`, which you create yourself in the Google Cloud console, in the working directory. **Never commit that file to a public repository.**

---

## Repository structure

```
passage/
├── header.py            # imports + global constants (line wavelengths, filter ranges, field lists, cosmology)
├── util.py              # shared utility functions/classes, including parse_args()
├── *.py                 # analysis scripts (see table below)
├── *.ipynb              # exploratory notebooks (lenstronomy_test.ipynb, test_emcee.ipynb)
└── pipes/               # BAGPIPES working directory (cats/, posterior/, plots/), created/used by bagpipes runs
```

---

## Scripts

The scripts are meant to be run from IPython with `run <script>.py [options]`, as in the header examples. `python <script>.py [options]` works as well. Unless noted otherwise, a script takes its options from `util.parse_args()`.

### Data reduction and spectral extraction

| Script | Description |
|---|---|
| `preprocess_raw_data.py` | Pre-processes raw `*rate.fits` files for a given field (based on the grizli `glass-niriss-wfss` notebook). |
| `make_flt_from_preprocessed.py` | Makes grism FLT files from pre-processed `*rate.fits` files for a field (based on grizli NIRISS notebooks). `make_flt_from_preprocessed1.py` and `make_flt_from_preprocessed2.py` are variants that follow notebook NB1 and NB2 respectively. |
| `make_beams_from_flt.py` | Extracts beams files from grism FLT files for given object(s) in a field. |
| `make_spectra_from_beams.py` | Extracts 1D and 2D spectra from existing beams files for given object(s) in a field. |
| `read_line_catalog.py` | Reads a field's spectroscopic (redshift) catalogue and plots the redshift distribution, with line coverage, for objects in a redshift/magnitude range. Its header note says it makes 1D/2D spectra from beam files, but the code reads and histograms the catalogue. |
| `run_passagepipe.py` | Runs Vihang's PASSAGEPipe from start to finish (or from a chosen step) for a given field. |
| `extract_spectrum_from_grism.py` | Extracts 1D spectra and 2D emission-line maps from calibrated grism data, following the method of Vulcani+15. |
| `make_glass_speccat.py` | Reads GLASS-NIRISS `full.fits` files (from PJW), builds a catalogue of integrated line fluxes from the headers and plots the redshift distribution. |
| `make_combined_animation_from_gdrive.py` | Batch script: downloads reduced PASSAGE data from Google Drive, runs `make_diagnostic_maps.py` and `combine_diagnostics_and_extractions.py`, and then `animate_png.py` to make an animation. |

### Spatially resolved diagnostics (individual galaxies)

| Script | Description |
|---|---|
| `make_diagnostic_maps.py` | **Core script.** Plots integrated 1D spectra and 2D emission-line maps from existing `.full.fits` files, propagating all uncertainties. Also makes line-ratio, BPT/AGN, SFR, metallicity and radial-profile products, with optional Voronoi binning. |
| `read_line_maps.py` | Reads grizli line-flux maps from any given file and computes derived quantities (BPT, metallicity, SFR maps, radial profiles). |
| `compare_metallicities.py` | Compares spatially resolved metallicity maps from different diagnostics for a set of galaxies. |
| `integrated_vs_summed.py` | Compares grizli integrated line fluxes, ratios and metallicities with values from summing the 2D emission-line maps. |
| `combine_diagnostics_and_extractions.py` | Combines extracted 1D/2D spectra and diagnostic maps of the same object(s) in a field into one figure. |
| `combine_diagnostics_and_extractions_from_venn.py` | Same as above, for objects listed in a Venn-diagram intersection produced by `get_field_stats.py`. |
| `compare_extractions.py` | Compares extracted 1D and 2D spectra of the same object(s) in a field. |
| `compute_re.py` | Computes effective radii for all objects in given PASSAGE field(s) and writes them to a FITS table. |
| `compute_psf_matched_maps.py` | Standalone script (own `argparse`) for PSF matching of emission-line/direct-image maps (NIRISS PSFs via `stpsf`, kernels via `pypher`). Its header describes it, apparently copied from `compute_re.py`, as computing effective radii. Run it in a Python 3.12 environment. |
| `make_toy_model.py` | Toy model of radial line-ratio profiles, showing the effects of convolution and noise. |

### Stacking

| Script | Description |
|---|---|
| `make_sfms_bins.py` | Bins the SFR–stellar-mass plane in several ways to find the best balance between more bins and more galaxies per bin. |
| `stack_emission_maps.py` | Stacks 2D grizli emission-line maps for objects in given field(s), in bins of mass and/or SFR (alignment, deprojection, r_e scaling). |
| `stack_emission_maps_old.py` | Older version of `stack_emission_maps.py`. |
| `stack_mock_maps.py` | Stacks mock 2D galaxy maps to test and debug the stacking algorithm. |
| `plot_stacked_maps.py` | Reads stacked emission-line maps, computes metallicity maps/gradients and plots them. |
| `plot_stacked_gradients.py` | Reads stacked emission-line maps, computes metallicity gradients and plots them (e.g. against SFMS offset). |
| `plot_stacked_dig.py` | Reads stacked emission-line maps, computes resolved DIG and SFR maps and plots them. |
| `compare_stacked_line_ratios.py` | Compares integrated emission-line flux ratios between 1D and 2D stacks. |
| `compute_NB_1dstack.py` | Computes metallicities with NebulaBayes from integrated line fluxes of the 1D stacks. |
| `compare_metallicity_maps.py` | Plots stacked metallicity maps from different stacking methods and the OIII scaling factor used in each. |
| `get_scaling_data.py` | Extracts OIII emission-line scaling data from FITS files. |

### SED fitting and stellar masses

| Script | Description |
|---|---|
| `compute_stellar_masses.py` | Computes stellar masses with BAGPIPES for PASSAGE galaxies that also have COSMOS2020 fluxes. Also plots filter transmission curves, SEDs and image cutouts. |
| `run_passage_sed.py` | Runs SED fitting for PASSAGE galaxies with COSMOS2020 fluxes. |
| `run_glass_sed.py` | Runs SED fitting for GLASS galaxies with UNCOVER fluxes. |
| `run_bagpipes_standalone.py` | Standalone BAGPIPES SED fitting for a list of galaxies with fluxes and redshifts (settings are hard-coded in `__main__`). |
| `diagnose_bagpipes.py` | Diagnostic BAGPIPES fit of a single object, using a photometry loader written by P. J. Watson (settings hard-coded). |
| `compare_sed_runs.py` | Compares quantities between two SED-fitting runs on the same data (output of `compute_stellar_masses.py`). |
| `compare_pjw_sed_fits.py` | Compares several runs of Peter Watson's SED fits with each other. |
| `get_bagpipes_spectra_for_etc.py` | Saves the best-fit BAGPIPES model spectrum of an object in a format the JWST ETC accepts. |

### Survey statistics, catalogues and population plots

| Script | Description |
|---|---|
| `get_field_stats.py` | Computes and plots field statistics (redshift, detected lines, magnitudes, Venn diagrams of selection conditions, pie/sunburst charts) for fields already run through `make_diagnostic_maps.py`. |
| `make_passage_plots.py` | Plots quantities from a PASSAGE dataframe produced by `get_field_stats.py` (e.g. mass–SFR, BPT, gradient vs. mass/redshift). |
| `make_cosmos_plots.py` | Plots quantities from the COSMOS2020 catalogue. |
| `compare_passage_cosmos_morph.py` | Compares morphological parameters between PASSAGE and COSMOS-Web. |
| `compare_line_finder.py` | Compares line fluxes and redshifts from different sources, given a spreadsheet. |
| `redshift_tests.py` | Compares grizli redshifts with redshifts from a wavelet decomposition. |
| `plot_passage_pie.py` | Pie chart of PASSAGE filter/orientation statistics, from the survey spreadsheet. |
| `make_cy2_plots.py` | Test plots for a Cycle 2 NIRISS WFSS field, based on PJW's catalogue. |

### Footprints, regions and images

| Script | Description |
|---|---|
| `plot_footprints.py` | Plots all PASSAGE field footprints over existing large-survey footprints and images from MAST. |
| `plot_footprints_standalone.py` | Standalone version of the above (own `argparse`, no dependence on `header.py`/`util.py`). |
| `make_region_files.py` | Generates region files for all PASSAGE field footprints (or other surveys, e.g. zCOSMOS, COSMOS2020). |
| `make_region_for_passage_objects.py` | Makes region files for all objects in a PASSAGE field (originally by Kalina/Mason, updated by Ayan). |
| `make_rgb_image.py` | Makes RGB images from multi-filter imaging for given field(s). |
| `make_rgb_image_cy5.py` | Makes COSMOS-Web RGB images for JWST Cycle 5 proposal targets. |

### Photoionisation models

| Script | Description |
|---|---|
| `plot_mappings_grid.py` | Makes line-ratio grids from MAPPINGS (or NebulaBayes) photoionisation models. |
| `plot_NB_results.py` | Plots NebulaBayes results for the PASSAGE and GLASS galaxies used in Acharyya+26. |

### Paper and proposal figures

| Script | Description |
|---|---|
| `plots_for_zgrad_paper.py` | Makes all plots for the PASSAGE metallicity-gradient paper (deliberately less flexible and partly hard-coded, for reproducibility). |
| `plots_for_stacked_paper.py` | Plots the stacked mass–metallicity and mass–metallicity-gradient relations against the literature. |
| `get_targets_cy5.py` | Plots locations and best-fit SED models of galaxies chosen for a JWST Cycle 5 proposal. |
| `make_fake_tmix.py` | Cartoon plot of t_mix vs. Z–SFR slope for a JWST Cycle 5 proposal. |
| `hst_prop_plots_pjw.py` | Plots a 2D grism spectrum and SFR/metallicity maps for a Par682 object (A&A-style figure, based on PJW's code; paths hard-coded). |

### Other datasets and miscellaneous

| Script | Description |
|---|---|
| `analyse_jades_spec.py` | Reads the JADES NIRSpec spectroscopic catalogue and plots quantities including BPT and DIG diagnostics. |
| `ifu_analysis.py` | Emission-line fitting, line maps and derived-property maps from an IFU datacube. |
| `narrow_band.py` | Computes a narrow-band image from a 3D IFU data cube (no command-line options). |
| `write_clump_catalog.py` | Writes a combined clump catalogue from several individual catalogues (no command-line options). |
| `make_shaded_histograms.py` | Computes histograms with shifting bins from a star catalogue and plots shaded histograms (own `argparse`). |

### Shared modules

| File | Description |
|---|---|
| `header.py` | Imports all packages and defines global constants. |
| `util.py` | Generic utility functions and classes used by the other scripts, including `parse_args()`. |

---

## Command-line options (`util.parse_args`)

Almost every script calls `util.parse_args()`, so they **all share one set of options**. Each script reads only the options relevant to it. The options are listed below in the groups used in `util.py`, which mostly name the script they were first added for, although many are used more widely. The *Default* column shows the real default in the code. Some help strings mention older default values.

Comma-separated list options include `--field`, `--id`, `--line_list`, `--filters`, `--plot_conditions`, `--Zdiag`, `--res`, `--exclude_lines` and `--slice_at_quantity*`.

`compute_psf_matched_maps.py`, `plot_footprints_standalone.py` and `make_shaded_histograms.py` define their own, separate `argparse` options. Run them with `--help` to see those.

#### General / paths / field selection (used across the codebase)

| Option | Type | Default | Description |
|---|---|---|---|
| `--input_dir` | str | None | Where do the input files reside? |
| `--output_dir` | str | None | Where do you want to store the outputs? |
| `--system` | str | `hd` | Which file system is the code being run on? |
| `--code_dir` | str | `/Users/acharyya/Work/astro/ayan_codes/passage/` | Where is the source code? |
| `--clobber` | flag | off | Over-write existing plots? Default is no. |
| `--silent` | flag | off | Suppress some generic print statements? Default is no. |
| `--keep` | flag | off | Keep existing plot windows open? Default is no. |
| `--forpaper` | flag | off | Format plots to paper quality? Default is no. |
| `--fortalk` | flag | off | Format plots suitable for putting in talks? Default is no. |
| `--drv` | str | `v1.0` | Which data reduction version? Default v0.6 |
| `--fontsize` | int | `15` | fontsize of plot labels, etc.; default is 15 |
| `--field` | str | `Par3` | Which passage field? Default is Par50 |
| `--do_only_fields` | str | None | Which passage field? Default is Par50 |
| `--id` | str | None | Object ID. Default is None |

#### Spectral extraction & line search (`make_spectra_from_beams.py`, `read_line_catalog.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--include_photometry` | flag | off | Include photometry while computing fit parameters? Default is no. |
| `--zmin` | float | `0.5` | minimum of redshift range within which to search for lines; default is 0.5 |
| `--zmax` | float | `1.0` | maximum of redshift range within which to search for lines; default is None |
| `--line_list` | str | `all` | Which emission lines to look for? Default is all |
| `--pixscale` | float | `0.04` | Pixel scale (in arcsec/pixel) of the thumbnails produced; default is 0.04 |
| `--nbins` | int | `5` | No. of bins for plotting the histogram. Default is 30 |
| `--mag_lim` | float | None | magnitude limit above which to search for targets; default is None |

#### Region files (`make_region_files.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--survey` | str | `passage` | Which survey to be used for making the region files? |
| `--split_regions_by_fields` | flag | off | Split regions into different files based on if they are contained within each PASSAGE fields? Default is no. |

#### Footprint plotting (`plot_footprints.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--bg` | str | `COSMOS` | Which survey to be used to plot background? Default is COSMOS |
| `--bg_file` | str | None | Which file to be used for plotting the background image? |
| `--bg_image_dir` | str | None | Which folder to be used for looking for the background image? |
| `--plot_zcosmos_objects` | flag | off | Overplot the (thousands of) zCOSMOS targets? Default is no. |
| `--plot_zcosmos_subset` | flag | off | Overplot the (few) zCOSMOS targets that overlap within COSMOS WFC3+ACS FoV? Default is no. |
| `--plot_cosmos2020_objects` | flag | off | Overplot the (millions of) COSMOS2020 targets? Default is no. |
| `--plot_cosmoswebb_objects` | flag | off | Overplot the (millions of) COSMOSWebb targets? Default is no. |
| `--plot_glass_objects` | flag | off | Overplot the GLASS-NIRISS targets? Default is no. |
| `--only_passage_regions` | flag | off | Overplot ONLY the PASSAGE Par regions? Default is no. |
| `--no_passage_regions` | flag | off | DO NOT overplot any PASSAGE Par region? Default is no. |
| `--fg_image_dir` | str | None | Which folder to be used for looking for the foreground image? |
| `--fg_file` | str | None | Which file to be used for plotting the foreground images? |
| `--plot_fg_data` | flag | off | Overplot the data of the foreground file? Default is no. |

#### Object selection for extraction

| Option | Type | Default | Description |
|---|---|---|---|
| `--skip_sep` | flag | off | Skip the Source Extraction Pipeline? Default is no. |
| `--do_all_obj` | flag | off | Reduce spectra and make beam files for ALL detected objects? Default is no. |
| `--re_extract` | flag | off | Re-extract ALL objects to be re-extracted? Default is no. |

#### PASSAGEPipe control (`run_passagepipe.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--dry_run` | flag | off | Do a dry run i.e., only make the config file without actually running PASSAGEPipe? Default is no. |
| `--start_step` | int | `1` | Starting step for PASSAGEPipe. Default is first step |
| `--do_download` | flag | off | Do stage 1 of PASSAGEPipe? Default is no. |
| `--do_prep` | flag | off | Do stage 2 of PASSAGEPipe? Default is no. |
| `--do_image` | flag | off | Do stage 3 of PASSAGEPipe? Default is no. |
| `--do_grism` | flag | off | Do stage 4 of PASSAGEPipe? Default is no. |
| `--do_extract` | flag | off | Do stage 5 of PASSAGEPipe? Default is no. |
| `--do_post` | flag | off | Do stage 6 of PASSAGEPipe? Default is no. |
| `--do_upload` | flag | off | Do stage 7 of PASSAGEPipe? Default is no. |
| `--download_from_mast` | flag | off | Download from MAST? Default is no. |
| `--clobber_download` | flag | off | Over-write existing files during downloading from MAST? Default is no. |
| `--redo_level1` | flag | off | Re-do Level1 of processing during stage 1 of PASSAGEPipe? Default is no. |
| `--filters` | str | None | Which filters are included for this field? Default is None |
| `--magmin` | float | `16` | magnitude lower limit for refined magnitude search during PASSAGEPipe; default is 16 |
| `--start_id` | int | `0` | Starting ID of the object whose spectra is to be extracted. Default is 0 |
| `--stop_id` | int | `10000` | Stopping ID of the object whose spectra is to be extracted. Default is all IDs till the end of the list |
| `--remake_figures` | flag | off | Re-make the figures made by PASSAGEPipe and tarball them? Default is no. |
| `--fit_redshift` | flag | off | Fit redshifts for this field (will take significantly longer)? Default is no. |

#### Diagnostic maps, binning, metallicity & AGN diagnostics (`make_diagnostic_maps.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--plot_target_frame` | flag | off | Annotate plot axes in the object/target frame of reference? Default is no. |
| `--arcsec_limit` | float | `1.0` | Half box size (in arcsec) of the thumbnails to plot; default is 1.5 |
| `--re_limit` | float | None | Effective radius to limit all analysis to; default is None (uses arcsec_limit) |
| `--radbin` | flag | off | Radially bin the 2D emission line maps? Default is no. |
| `--vorbin` | flag | off | Voronoi bin the 2D emission line maps? Default is no. |
| `--voronoi_snr` | float | `3` | Target SNR to Voronoi bin the emission line maps to; default is 3 |
| `--voronoi_line` | str | `Hb` | Which emission line to be used for computing the Voronoi bins? Default is None i.e., the given emission line itself |
| `--flam_max` | float | None | Maximum y-axis limit for f_lambda (in units of 1e-19 ergs/s/cm^2/A); default is None |
| `--plot_radial_profiles` | flag | off | Plot radial profiles corresponding to the 2D maps? Default is no. |
| `--snr_cut` | float | None | Impose an SNR cut on the emission line maps to; default is None |
| `--only_seg` | flag | off | Cut out the emission line plots corresponding to the grizli segmentation map? Default is no. |
| `--write_file` | flag | off | Write the measured quantities to a master dataframe? Default is no. |
| `--plot_mappings` | flag | off | Plot emission line locations as per MAPPINGS predictions (will lead to crowding of many lines)? Default is no. |
| `--hide` | flag | off | Hide (do not display) the plots just made? Default is no. |
| `--trim_filter_by_wavelength_factor` | float | `0.05` | Impose a trimming factor on wavelength for each filter, to be applied on both blue and red ends of a filter; default is 0.05 (i.e. 5%) |
| `--plot_starburst` | flag | off | Plot the starbursty-ness map instead of the full diagnostic figure? Default is no. |
| `--plot_slope_vs_mass` | flag | off | Plot the slope of Ha/F115W profile vs stellar mass instead of the full diagnostic figure? Default is no. |
| `--plot_vorbin` | flag | off | Plot the voronoi bins? Default is no. |
| `--plot_snr` | flag | off | Plot the SNR map for a given 2D plot? Default is no. |
| `--plot_metallicity` | flag | off | Plot the metallicity map instead of the full diagnostic figure? Default is no. |
| `--test_cutout` | flag | off | Plot the cutout 2D clear image as a testing phase? Default is no. |
| `--plot_direct_filters` | flag | off | Plot the direct filter images instead of the full diagnostic figure? Default is no. |
| `--debug_vorbin` | flag | off | Do extra plots and prints for debugging voronoi binning? Default is no. |
| `--do_not_correct_flux` | flag | off | Skip the step where it corrects for certain belnded line fluxes e.g., OIII5007, Ha, SII 6717? Default is no. |
| `--plot_AGN_frac` | flag | off | Plot AGN fraction 2D map (based on BPT diagram)? Default is no. |
| `--diverging_cmap` | str | `vik` | Which diverging colormap to use (out of managua, vanimo, lisbon, berlin)? Default is cork |
| `--Zbranch` | str | `low` | Which R23 branch to be used (choose between high/low)? Default is low |
| `--plot_ionisation_parameter` | flag | off | Plot the plot_ionisation_parameter map along with metallicity? Default is no. |
| `--ignore_combined_method` | flag | off | Ignore the combined method (S6 of KD02) while computing R23 metallicity and rely solely on R23? Default is no. |
| `--Zdiag` | str | `KD02_R23` | Which metallicity diagnostic to use (choose between KD02_R23,R23,R3,O3S2,O3O2,S2,R2,RS32,Te,P25,NB? Default is KD02_R23 |
| `--debug_Zdiag` | flag | off | Make additional plots to debug the metallicity diagnostic implementation? Default is no. |
| `--mask_agn` | flag | off | Mask out the AGN-dominated pixels from all metallicity estimates? Default is no. |
| `--plot_circle_at_arcsec` | float | None | Radius in arcseconds of a circle to be plotted on every 2D map; default is None |
| `--plot_ratio_maps` | flag | off | Plot the line ratio maps for a given 2D plot? Default is no. |
| `--AGN_diag` | str | None | Which AGN-SF BPT-like diagnostic to use (choose between VO87,H21,O2O3,O2Hb,Ne3O2? Default is None |
| `--use_variable_N2Ha` | flag | off | Use variable Ha/(NII + Ha) ratio across the face of the galaxy, to compute the Ha for the x-axis of BPT diagram, instead of constant 0.82? Default is no. |
| `--no_text_on_plot` | flag | off | Skip putting text annotations on plot2D? Default is no. |
| `--plot_models` | flag | off | Overplot MAPPINGS photoionisation models on the BPT diagram? Default is no. |
| `--plot_DIG` | flag | off | Plot DIG diagnostics? Default is no. |
| `--output_subdir` | str | None | Any specific subdirectory (with output_dir) to put output files in; default is None (i.e. files will be put in output_dir) |
| `--use_original_NB_grid` | flag | off | Use the original, unmodified NebulaBayes grid? Default is no. |
| `--exclude_lines` | str | `''` | Which lines to be excluded for metallicity measurement with NB? Default is empty string, i.e., use all available lines |
| `--radius_max` | float | None | Impose a radius (kpc) on radial plots, to be appliedduring radial fitting; default is None i.e. extends up to the full extent of the cutout defined by args.arcsec_limit |
| `--only_integrated` | flag | off | Analyse only the integrated fluxes? Default is no. |
| `--kernel_mode` | str | `linear_interp` | Mode to be used for astropy Box2DKernel? Default is linear_interp |
| `--kernel_size` | float | `3` | Kernel size to be used for astropy Box2DKernel? Default is 3 |
| `--dered_in_NB` | flag | off | Make NebulaBayes de-redden the lines? Default is no (i.e., do de-reddening separately before calling NB) |
| `--debug_offset` | flag | off | Do extra plots and prints for debugging offset calculation from center? Default is no. |
| `--debug_re` | flag | off | Do extra plots and prints for debugging effective radius calculation? Default is no. |
| `--use_C25` | flag | off | Use the Cataldi+2025 calibrations rather than Curti+2020? Default is no. |
| `--use_elliptical_bins` | flag | off | Make elliptical bins instead of radial? Default is no. |

#### Sample statistics & Venn-diagram selection (`get_field_stats.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--EW_thresh` | float | `100.0` | Rest-frame EW threshold to consider good detection for emission line maps; default is 300 |
| `--SNR_thresh` | float | `10.0` | SNR threshold to consider good detection for emission line maps; default is 10 |
| `--log_SFR_thresh` | float | `0` | SFR threshold (in log) to consider highly star-forming; default is 0 |
| `--log_sSFR_thresh` | float | `-9` | specific SFR threshold (in log) to consider highly star-forming; default is 0 |
| `--do_all_fields` | flag | off | Include ALL available fields? Default is no. |
| `--merge_visual` | flag | off | Include visually inspected dataframe for Venn diagrams? Default is no. |
| `--plot_conditions` | str | `detected` | Which conditions are plotted in the Venn diagram? Default is None |
| `--plot_EW_hist` | flag | off | Plot EW histograms for each line? Default is no. |
| `--clobber_venn_df` | flag | off | Over-write existing dataframe which is a result of intersection of Venn diagram? Default is no. |
| `--a_thresh` | float | `2.4` | a_image (semi-major axis in pixels) threshold to consider good detection for emission line maps; default is 2.4 |
| `--plot_pie` | flag | off | Plot pie chart instead of Venn diagram? Default is no. |
| `--plot_sunburst` | flag | off | Plot sunburst chart instead of Venn diagram? Default is no. |
| `--plot_columns` | flag | off | Plot (user input) columns vs each other for the entire cross-matched dataset? Default is no. |
| `--clobber_cosmos` | flag | off | Over-write existing COSMOS dataframes (subset of columns)? Default is no. |

#### Catalogue plotting (`make_cosmos_plots.py`, `make_combined_animation_from_gdrive.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--xcol` | str | `lp_mass_best` | Column name in COSMOS2020 catalog to be used as the quantity on x-axis? Default is lp_mass_best |
| `--ycol` | str | `lp_SFR_best` | Column name in COSMOS2020 catalog to be used as the quantity on y-axis? Default is lp_SFR_best |
| `--colorcol` | str | `ez_z_phot` | Column name in COSMOS2020 catalog to be used as the color axis? Default is ez_z_phot |
| `--only_download` | flag | off | Perform only the downloading (from GDrive) step for each field? Default is no. |

#### PASSAGE population plots (`make_passage_plots.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--plot_BPT` | flag | off | Plot BPT? Default is no. |
| `--plot_separately` | flag | off | Plot BPTs separetly for each object? Default is no. |
| `--plot_flux_vs_mag` | flag | off | Plot line flux vs mag for each object? Default is no. |
| `--foggie_comp` | flag | off | Plot Zgrad vs redshift to exact same limits as the FOGGIE plot, for comparison? Default is no. |
| `--use_only_good` | flag | off | Use only the pre-determined good galaxies? Default is no. |
| `--plot_full_BPT` | flag | off | Plot BPT for the full speccat of a given PASSAGE field? Default is no. |
| `--log_colorcol` | flag | off | Take log of the quantity before color coding? Default is no. |
| `--plot_mass_excitation` | flag | off | Plot mass-excitation diagram for the sample? Default is no. |
| `--plot_full_mass_excitation` | flag | off | Plot mass-excitation diagram for the full speccat of a given PASSAGE field? Default is no. |

#### SED fitting with BAGPIPES (`compute_stellar_masses.py`, `run_passage_sed.py`, `run_glass_sed.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--plot_transmission` | flag | off | Plot transmission curves for all filters? Default is no. |
| `--plot_SED` | flag | off | Plot SED for all filters? Default is no. |
| `--plot_niriss_direct` | flag | off | Plot 2D NIRISS direct images? Default is no. |
| `--plot_filter_cutouts` | flag | off | Plot 2D image cutouts? Default is no. |
| `--plot_cutout_errors` | flag | off | Plot 2D uncertainty maps of cutouts? Default is no. |
| `--plot_all` | flag | off | Plot cutouts for ALL filters? Default is no. |
| `--fit_sed` | flag | off | Fit SEDs? Default is no. |
| `--run` | str | `first_try` | Which run label should be assigned to the SED fit (this decides subfolders where results are stored)? Default is "first_try" |
| `--ncpus` | int | `1` | No. of processors to use for BAGPIPES. Default is all (4) |
| `--clobber_sed_photcat` | flag | off | Over-write existing phot cat to be used for SED fitting with bagpipes? Default is no. |
| `--use_only_bands` | str | None | Which bands to be used for SED fitting with bagpipes? Default is None, i.e., use all bands |
| `--plot_restframe` | flag | off | Plot fitted SED in restframe? Default is no. |
| `--log_x` | flag | off | Plot x-axis of SED in log scale? Default is no. |
| `--test_sed` | int | None | Fit and plot just one object fo the given ID SED as a test? Default is None |
| `--include_cosmoswebb` | flag | off | Include COSMOS Webb filters in the SED fitting? Default is no. |
| `--do_field` | str | None | To run SED fitting on all overlapping objects of a given PASSAGE field? Default is None, i.e., use all fields |

#### Toy model (`make_toy_model.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--res` | str | `0.2` | Resolution element to convolve toy model by, as a fraction of the full radial extent; default is 0.2 |
| `--num_line` | str | `sii` | Which line to be used as the numerator? Default SII |
| `--den_line` | str | `ha` | Which line to be used as the denominator? Default Ha |
| `--num_snr` | float | None | SNR with which to add noise for the numerator line profile; default is no noise |
| `--den_snr` | float | None | SNR with which to add noise for the denominator line profile; default is no noise |

#### Photoionisation-model grids (`plot_mappings_grid.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--ynum_line` | str | `OIII` | Which line to be used as the numerator on y-axis? Default OIII |
| `--yden_line` | str | `Hb` | Which line to be used as the denominator on y-axis? Default Hb |
| `--xnum_line` | str | `SII` | Which line to be used as the numerator on x-axis? Default SII |
| `--xden_line` | str | `Ha` | Which line to be used as the denominator on x-axis? Default Ha |
| `--mappings_dir` | str | `/Users/acharyya/Work/astro/Mappings` | Where do MAPPINGS files reside? |
| `--geometry` | str | `s` | Models corresponding to which geometry to be used; choose between s (spherical) and p(plane parallel)? Default s |
| `--iso` | str | `P` | Use isobaric (P) or isodensity (d) models? Default P |
| `--quantity1` | str | `Z` | Column name for quantity1 in the ratios dataframe; Default is Z |
| `--quantity2` | str | `log(q)` | Column name for quantity3 in the ratios dataframe; Default is log(q) |
| `--quantity3` | str | `log(P/k)` | Column name for quantity3 in the ratios dataframe; Default is log(P/k) |
| `--slice_at_quantity1` | str | None | Value of quantity1 to which the model will be curtailed to? Default is None, i.e., use all values |
| `--slice_at_quantity2` | str | None | Value of quantity2 to which the model will be curtailed to? Default is None, i.e., use all values |
| `--slice_at_quantity3` | str | None | Value of quantity3 to which the model will be curtailed to? Default is None, i.e., use all values |
| `--plot_grid` | flag | off | Plot grid of two line ratios? Default is no. |
| `--plot_model` | flag | off | Plot a line ratio vs model parameters? Default is no. |
| `--annotate` | flag | off | Annotate the ratio grid plot with arrows? Default is no. |
| `--fit_y_envelope` | flag | off | Fit an envelope for the maximum y envelope in a given model grid? Default is no. |
| `--phot_models` | str | `MAPPINGS` | Name of the photoionisation model grid to use; Choose between MAPPINGS and NebulaBayes; Default is MAPPINGS |
| `--xmin` | float | None | min x-axis limit for the plot; Default is MAPPINGS, i.e., calculated automatically |
| `--xmax` | float | None | max x-axis limit for the plot; Default is MAPPINGS, i.e., calculated automatically |
| `--ymin` | float | None | min y-axis limit for the plot; Default is MAPPINGS, i.e., calculated automatically |
| `--ymax` | float | None | max y-axis limit for the plot; Default is MAPPINGS, i.e., calculated automatically |

#### Grism extraction (`extract_spectrum_from_grism.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--extract_arcsec` | float | `0.5` | Spatial (cross-dispersion) extent in arcseconds from within which grism 2D spectra will be extracted; default is 0.5 |
| `--debug_zero_order` | flag | off | Debug mode to find the zero order location in the grism image? Default is no. |

#### Metallicity-gradient paper plots (`plots_for_zgrad_paper.py`, `integrated_vs_summed.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--debug_Zsfr` | flag | off | Debug the metallicity-sfr plots? Default is no. |
| `--histbycol` | str | None | Column name whose average per bin would be shown on line ratio histogram y-axis; Default is None, i.e., the usual counts will be on histogram y-axis |
| `--clobber_mcmc` | flag | off | Over-write existing MCMC file? Default is no. |
| `--fit_correlation` | flag | off | Fit a slope between x and y? Default is no. |
| `--glass_version` | str | `pjw_extractions_v4` | Which GLASS data reduction version? Default orig |
| `--nocolorcoding` | flag | off | No color-coding for scatter plots? Default is no. |

#### JWST ETC & IFU analysis (`get_bagpipes_spectra_for_etc.py`, `ifu_analysis.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--input_etc_dir` | str | None | Where do the input ETC files reside? |
| `--input_file` | str | `/Users/acharyya/Work/astro/jwst_uvit_cospar/project/science_ready_data/5001-GS/f170lp_g235h-f170lp_s3d.fits` | Full path name of the input IFU datacube |
| `--wave_axis` | int | `3` | Axis of the wavelength dimension in the IFU datacube. Default is 3 |
| `--contmask_lambda` | float | `50` | Velocity window half-width for masking the spectra before fitting continuum. Default is 200 km/s |

#### Sample cuts & SFMS binning (`make_sfms_bins.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--plot_mex` | flag | off | Plot the Mass excitation diagram for the passage sample? Default is no. |
| `--inc_cut` | float | None | Restricts the sample to inclination > inc_cut. Default is None, i.e., no cut |
| `--zcut` | str | None | Restricts the sample to zlim[0] < z < zlim[1]. Default is None, i.e., no cut |
| `--cut_z_flag` | int | None | Restricts the sample to z_flag (from Huberty+26) < cut_z_flag. Default is None, i.e., no cut |
| `--npa` | int | None | Restricts the sample to number of PAs = npa. Default is None, i.e., no cut based on nPA |
| `--annotate_bins` | flag | off | Annotate the number of galaxies in each bin? Default is no. |
| `--nocolorbar` | flag | off | Hide the colorbar in the plots? Default is no. |
| `--include_hst` | flag | off | Include objects from the HST follow-up fields for stacking? Default is no. |
| `--include_par682` | flag | off | Include objects from Par682 for stacking? Default is no. |
| `--include_cosmos2020` | flag | off | Include SED fit results from COSMOS2020 in addition to COSMOSWeb? Default is no. |
| `--sn_cut_o3` | float | None | Restricts the sample to sn_OIII < sn_cut_OIII. Default is None, i.e., no cut |
| `--sn_cut_ha` | float | None | Restricts the sample to sn_Ha < sn_cut_Ha. Default is None, i.e., no cut |
| `--sn_cut_hb` | float | None | Restricts the sample to sn_Hb < sn_cut_Hb. Default is None, i.e., no cut |
| `--sn_cut_all` | float | None | Restricts the sample to S/N of ALL required lines to < sn_cut_all. Default is None, i.e., no cut |
| `--clobber_sample` | flag | off | Re-make the sample dataframe? Default is no. |

#### Stacking (`stack_emission_maps.py`, `stack_mock_maps.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--debug_align` | flag | off | Debug the alignment, deprojection, rotation of emission line maps? Default is no. |
| `--npix_side` | int | `20` | Size of the stacked emission maps in pixels? Default is 20 |
| `--bin_by_sfh` | flag | off | Compute the bins based on the SFH parameterisation? Default is no. |
| `--bin_by_sfh_mass` | flag | off | Compute the bins based on the SFH parameterisation and stellar mass? Default is no. |
| `--bin_by_distance` | flag | off | Compute the stellar mass-SFR bins based on the distance from the SFMS? Default is no. |
| `--bin_by_distance_mass` | flag | off | Compute the stellar mass-SFR bins based on the distance from the SFMS as well as stellar mass? Default is no. |
| `--adaptive_bins` | flag | off | Compute the stellar mass-SFR bins in an adaptive way? Default is no. |
| `--voronoi_bins` | flag | off | Compute the stellar mass-SFR bins using Voronoi binning? Default is no. |
| `--min_gal_per_bin` | int | None | Minimum galaxies allowed in one bin, if binning adaptively; Default is None |
| `--max_gal_per_bin` | int | `20` | Maximum galaxies allowed in one bin, if binning adaptively; Default is 20 |
| `--max_gal_per_page` | int | `10` | Maximum galaxies allowed on one page of the PDF; Default is 10 |
| `--debug_bin` | flag | off | Debug just one bin (instead of going through all the bins? Default is no. |
| `--skip_deproject` | flag | off | Skip the step of deprojecting each galaxy based on the inclination? Default is no. |
| `--skip_re_scaling` | flag | off | Skip the step of rescaling each galaxy based on its effective radius, and rescale based on kpc instead? Default is no. |
| `--kpc_limit` | float | `5` | Physical kpc radius to limit all analysis to, only if skip_re_rescale is True; default is 5 kpc |
| `--clobber_mock` | flag | off | Overwrite the already saved mock galaxy maps? Default is no. |
| `--scaling_line` | str | `OIII` | Which emission line flux to scale by? Perhaps choose between OIII and H-alpha Default is OIII |

#### Stacked maps, NebulaBayes priors & spatial binning (`plot_stacked_maps.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--fold_maps` | flag | off | Fold the stacked emission line maps along major and minor axis first, before computing metallicity? Default is no. |
| `--debug_folding` | flag | off | Debug the folding of emission line maps? Default is no. |
| `--plot_line_maps` | flag | off | Plot the stacked emission line maps? Default is no. |
| `--plot_line_and_metallicity` | flag | off | Plot the stacked emission line maps side by side to metallicity map? Default is no. |
| `--plot_line_and_bpt` | flag | off | Plot the stacked emission line maps side by side to BPT map? Default is no. |
| `--plot_minor_major_profile` | flag | off | Plot the minor axis and major axis radial profiles separately? Default is no. |
| `--reset_bd` | flag | off | Manually reset the Hbeta flux to Halpha/2.86 if the measured Balmer decrement happens to be < 2.86, while running NB? Default is no. |
| `--nb_prior` | flag | off | Use low-Z branch favoring prior while running NB? Default is no. |
| `--nb_mass_prior` | flag | off | Use Z branch as per mass, while running NB? Default is no. |
| `--nb_central_prior` | flag | off | Use Z branch of the integrated measurement as the branch for all spatial bins, while running NB? Default is no. |
| `--bin_spatial` | flag | off | Enable 2D Voronoi spatial binning on stacked line maps |
| `--target_snr` | float | `2.0` | Target S/N for Voronoi binning |
| `--target_line` | str | `HB` | Target line used for Voronoi binning S/N criteria |
| `--outer_mask_line` | str | `OIII` | Line map used for pre-binning outskirt S/N cut |
| `--outer_mask_snr` | float | `1.0` | Minimum S/N for pre-binning footprint mask |

#### Stacked gradients (`plot_stacked_gradients.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--overplot_literature` | flag | off | Overplot the SFMS relations from the literature? Default is no. |
| `--overplot_passage` | flag | off | Overplot the PASSAGE data points on the SFMS relation? Default is no. |
| `--plot_sfms_vs_grad` | flag | off | Plot the delta SFMS vs stacked gradients in a separate plot? Default is no. |
| `--do_all_stacks` | flag | off | Plot the delta SFMS vs stacked gradients for ALL available stacks in the same plot? Default is no. |

#### Redshift tests (`redshift_tests.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--include_all_lines_in_linelist` | flag | off | Include all lines in the cwt linelist (vs only the strongest line)? Default is no. |

#### Line-map reading (`read_line_maps.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--mask_arcsec` | float | None | Mask everything outside radius of specified arcsecond? Default is None, i.e., do not mask |
| `--plot_met_sfr` | flag | off | Plot the metallicity + SFR maps instead of the full diagnostic figure? Default is no. |

#### Stacked DIG (`plot_stacked_dig.py`)

| Option | Type | Default | Description |
|---|---|---|---|
| `--plot_quant` | str | `sfr` | Radial profile of which quantity to plot? Choose between sfr, logOH and cdig, default is sfr |

#### Miscellaneous

| Option | Type | Default | Description |
|---|---|---|---|
| `--log_mass_cut` | float | None | Consider only galaxies above this stellar mass cut-off; default is None, so no mass-based cut |

---

## Usage examples

These examples are taken from the script headers. Run them from IPython in the repository directory (`run ...`), or swap `run` for `python`. Paths shown are the author's; replace them with your own, or leave them out to use the `--system`-based defaults.

**Grism reduction and extraction**

```bash
run run_passagepipe.py --field Par61 --zmin 0.1 --zmax 8 --filters F115W,F150W
run run_passagepipe.py --field Par6 --zmin 0.1 --zmax 8 --filters F115W,F150W --drv 0.5 --ncpus 2 --fit_redshift
run make_beams_from_flt.py --input_dir /path/to/passage_data/ --output_dir /path/to/passage_output/ --field Par50 --id 3667
run make_spectra_from_beams.py --field Par28 --do_all_obj --zmin 0.1 --zmax 8
run extract_spectrum_from_grism.py --field Par028 --drv 0.5 --id 1303,1934,2867,300 --arcsec_limit 3 --plot_circle_at_radius 1 --test_cutout --debug_zero_order
```

**Diagnostic maps for individual galaxies**

```bash
run make_diagnostic_maps.py --field Par50 --id 823 --plot_radial_profiles
run make_diagnostic_maps.py --field Par50 --id 823 --pixscale 0.2 --vorbin --voronoi_line Ha --voronoi_snr 3 --plot_radial_profiles
run make_diagnostic_maps.py --field Par51 --do_all_obj --plot_radial_profiles --only_seg --snr_cut 3 --write_file
run make_diagnostic_maps.py --field Par28 --id 58,646,1457,1588,2195,2343 --plot_metallicity --vorbin --voronoi_snr 3 --plot_radial_profile --only_seg
run compare_metallicities.py --field Par028 --id 300 --only_seg --vorbin --voronoi_line NeIII-3867 --voronoi_snr 4 --drv 0.5 --AGN_diag Ne3O2 --Zdiag O3O2,R3,NB --Zbranch low --colorcol radius --debug_Zdiag --exclude_line SII
run read_line_maps.py --Zdiag R23 --use_C25 --AGN_diag Ne3O2 --mask_arcsec 0.3 --arcsec_lim 0.5 --plot_BPT --snr_cut 1
run combine_diagnostics_and_extractions.py --field Par61 --plot_radial_profiles --only_seg --snr_cut 3 --keep --id 38
```

**Sample selection and population plots**

```bash
run get_field_stats.py --field Par61 --mag_lim 26 --line_list OII,OIII,Ha
run get_field_stats.py --line_list OIII,Ha --do_all_fields --plot_conditions EW,mass,PA --clobber_venn --EW_thresh 300
run get_field_stats.py --line_list Ha --do_all_fields --plot_sunburst
run make_passage_plots.py --line_list OIII,Ha --plot_conditions EW,mass,PA --xcol lp_mass --ycol logOH_slope --colorcol redshift
run make_cosmos_plots.py --xcol lp_mass_best --ycol lp_SFR_best --colorcol ez_z_phot
```

**SED fitting**

```bash
run compute_stellar_masses.py --line_list Ha --plot_conditions SNR,mass,F115W,F150W,F200W --fit_sed --run narrow_z
run run_passage_sed.py --field Par028 --use_only_bands acs,niriss,nircam,miri --run only_st --plot_restframe --fit_sed --test_sed 1303
run run_glass_sed.py --use_only_bands acs,wfc3,niriss,nircam,miri --run for_paper_only_st --clobber_sed_photcat
run compare_sed_runs.py --line_list Ha --plot_conditions SNR,mass,F115W,F150W,F200W --drv 0.1 --run all_ground_based,all_space_based --id 3139
```

**Stacking and stacked-gradient analysis**

```bash
run make_sfms_bins.py --system ssd --do_all_fields --cut_z_flag 4 --overplot_passage --overplot_literature --annotate_bins
run stack_emission_maps.py --system ssd --do_all_fields --do_all_obj --cut_z_flag 4 --adaptive_bins --bin_by_distance_mass --skip_deproject --npa 2 --scaling_line Ha
run plot_stacked_maps.py --system ssd --do_all_fields --Zdiag NB --plot_line_and_metallicity --plot_radial_profiles --adaptive_bins --bin_by_distance_mass --fold_maps
run plot_stacked_gradients.py --system ssd --do_all_fields --Zdiag R23 --use_C25 --adaptive_bins --bin_by_distance_mass --fold_maps --plot_sfms_vs_grad
run plot_stacked_dig.py --system ssd --do_all_fields --plot_radial_profiles --cut_z_flag 4 --adaptive_bins --bin_by_distance_mass --fold_maps --skip_deproject --plot_quant cdig,sfr,logOH
run compute_NB_1dstack.py --system ssd --nb_mass_prior
run stack_mock_maps.py --field Par999 --re_limit 2 --do_all_obj
```

**Footprints, regions, models and paper figures**

```bash
run plot_footprints.py --bg COSMOS --plot_zcosmos_objects
run make_region_files.py --survey cosmos2020 --split_regions_by_fields
run make_rgb_image.py --system ayan_ssd --field Par034
run plot_mappings_grid.py --plot_grid --ynum_line OIII --yden_line Hb --xnum_line SII --xden_line Ha,NII --slice_at_quantity3 5 --annotate
run make_toy_model.py --drv 0.5 --num_line sii --den_line ha --num_snr 5 --den_snr 2 --res 0.2
run plots_for_zgrad_paper.py --AGN_diag Ne3O2 --glass_version pjw_extractions_v4 --annotate
run plots_for_stacked_paper.py --system ssd --do_all_fields --Zdiag NB --adaptive_bins --bin_by_distance_mass --fold_maps --skip_deproject --cut_z_flag 4
```

A typical workflow for one field:
1. Reduce and extract with PASSAGEPipe/grizli (`run_passagepipe.py`, or `make_beams_from_flt.py` → `make_spectra_from_beams.py`).
2. Make the per-object diagnostic maps (`make_diagnostic_maps.py ... --write_file`).
3. Collect field statistics and select samples (`get_field_stats.py`).
4. Fit SEDs (`compute_stellar_masses.py` / `run_passage_sed.py`).
5. Make the population plots (`make_passage_plots.py`), or stack (`make_sfms_bins.py` → `stack_emission_maps.py` → `plot_stacked_maps.py` / `plot_stacked_gradients.py`).

---

## Notes

- Some option names in the header examples are shortened forms that argparse expands to a unique full option, e.g. `--arcsec_lim` → `--arcsec_limit` and `--clobber_venn` → `--clobber_venn_df`. A few examples use options that are no longer defined in `parse_args()`, e.g. `--plot_circle_at_radius` (the current option is `--plot_circle_at_arcsec`) and `--Par008` (use `--field Par008`). Check `--help` if an example fails.
- `header.py` imports many heavy packages and turns on IPython `autoreload` when run inside IPython.
- Many default paths are hard-coded to the author's machine (in `util.parse_args()` and inside several scripts, e.g. `hst_prop_plots_pjw.py`, `run_bagpipes_standalone.py`, `diagnose_bagpipes.py`, `narrow_band.py`). Change them before running.
- The `pipes/` directory is the BAGPIPES working directory, where fit catalogues, posteriors and plots are stored.
- `stack_emission_maps_old.py` and `make_flt_from_preprocessed{1,2}.py` are older or alternative versions kept for reference.
