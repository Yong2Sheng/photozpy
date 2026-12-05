# photozpy

A Python pipeline for photometry and photo-z–related analysis (Swift/UVOT + SARA images).

[Read the documentation](https://yong2sheng.github.io/photozpy/) for installation,
workflow tutorials, and the Python API reference.

## Recommended workflow

- Use **conda** to manage Python dependencies.
- Install the external **Astrometry.net** solver separately for local plate solving (see step 5).
- Use **pip only** for installing `photozpy` in **editable** mode:
  - `python -m pip install -e . --no-deps`

## Installation

### 1) Install conda

Install Anaconda (or Miniconda/Miniforge3) following the installation guide for your chosen distribution.

### 2) Clone the repository

```bash
git clone https://github.com/Yong2Sheng/photozpy.git
cd photozpy
```

### 3) Create and activate the conda environment

Create the environment from `environment.yml`. The `-n photozpy` option overrides the name defined in the YAML file:

```bash
conda env create -f environment.yml -n photozpy
```

Activate the environment using the name specified above:

```bash
conda activate photozpy
```

If you edit `environment.yml` later, update the environment with:

```bash
conda env update -f environment.yml -n photozpy --prune
```

### 4) Install `photozpy` in editable mode and install pre-push hooks

From the repository root (same folder as `pyproject.toml`):

```bash
python -m pip install -e . --no-deps
pre-commit install -f

```

Manually run the same checks that would run on push:

```bash
pre-commit run --all-files --hook-stage pre-push
```

### 5) Install and configure local plate solving on macOS

Local plate solving requires the external Astrometry.net program `solve-field` and astrometric index files. These are installed separately from the conda environment. They are not required when using the online Astrometry.net API.

#### Install Astrometry.net

Install [Homebrew](https://brew.sh/) first, then run:

```bash
brew install astrometry-net
```

On Apple Silicon, use native ARM Homebrew. After activating the Photozpy conda environment, check that the solver is available:

```bash
command -v solve-field
solve-field --version
```

Photozpy invokes `solve-field` through `PATH`, so it must also be available to the Python or Jupyter process running the pipeline.

#### Download the SARA index files

For the SARA setup, download the 5200-series LIGHT indexes `5203`, `5204`, and `5205`, with 48 tiles per scale (144 files total). Other telescope setups may require different indexes; see the [Astrometry.net index guide](https://astrometry.net/doc/readme.html#getting-index-files).

Install `wget` if it is not already available:

```bash
brew install wget
```

Run the following from the repository root in Bash or zsh. The files are downloaded from the [5200-series LIGHT directory](https://portal.nersc.gov/project/cosmo/temp/dstn/index-5200/LITE/) into `data/astrometry-indexes/` inside the repository:

```bash
mkdir -p data/astrometry-indexes

for j in 5203 5204 5205; do
  for ((i=0; i<48; i++)); do
    I=$(printf '%02d' "$i")
    wget -c -P data/astrometry-indexes \
      "https://portal.nersc.gov/project/cosmo/temp/dstn/index-5200/LITE/index-${j}-${I}.fits" || break 2
  done
done
```

If a download fails, resolve the reported error and rerun the loop; `-c` resumes partial downloads.

Only `/data/astrometry-indexes/` is excluded by `.gitignore`; other small files under `data/` can still be tracked in Git. The indexes are local external data and are not included when cloning the repository.

#### Configure the index directory

After `brew install astrometry-net` completes successfully, locate the default configuration file provided by the installation:

```bash
ls "$(brew --prefix astrometry-net)/etc/astrometry.cfg"
```

From the repository root, obtain the absolute index directory path:

```bash
(cd data/astrometry-indexes && pwd)
```

Open `astrometry.cfg` in a text editor. Set an `add_path` entry to the absolute directory path printed above, replacing the default index-directory entry or adding one if none is present. Enable automatic index loading by ensuring the file contains a line consisting of `autoindex` without a leading `#`. If the line is `#autoindex`, remove the `#`; if it is absent, add it. The relevant settings should look like this:

```text
add_path /absolute/path/to/photozpy/data/astrometry-indexes
autoindex
```

Replace `/absolute/path/to/photozpy/data/astrometry-indexes` with the actual absolute directory path; do not use `~` or `$HOME` inside the configuration file. Keep the other configuration settings unchanged and save the file. `autoindex` is a configuration directive, not a separate package to install.

#### Verify local solving

Test with a FITS image and write the outputs to a new directory:

```bash
solve-field /absolute/path/to/test.fits \
  --no-plots \
  --dir /absolute/path/to/new-test-output
```

Confirm that solving succeeds and inspect the resulting WCS. The version check alone does not verify that the index files are configured correctly.

### 6) Install DS9 for interactive workflows

Photozpy's interactive DS9 workflows require a separately installed [SAOImage DS9](https://sites.google.com/cfa.harvard.edu/saoimageds9/download). Install the version appropriate for your operating system and open DS9 before starting an interactive workflow; Photozpy does not launch DS9 automatically.

Photozpy communicates with DS9 through the XPA commands `xpaget` and `xpaset`. The `xpa` package is included in `environment.yml`; both commands must be available on `PATH` in the Python or Jupyter environment running Photozpy. With that environment activated and DS9 running, verify communication with:

```bash
xpaget ds9 version
```

This should return the running DS9 version. DS9 is required for the interactive DS9 features, rather than for every pipeline operation.

#### Image review from a notebook on macOS

`ImageReviewer` runs its Tk controls in a separate Python process by default
on macOS. Quit closes that process and its Dock application, while the notebook
kernel stays alive. DS9 itself remains open. Restart the notebook kernel once
after updating from the older in-process reviewer to clear its native Tk state.

```python
from pathlib import Path
from photozpy import ImageReviewer

night = Path("/absolute/path/to/working-night")
images = sorted(
    path for path in night.iterdir()
    if path.is_file()
    and not path.name.startswith(".")
    and path.suffix.lower() in {".fits", ".fit", ".fts"}
)
reviewer = ImageReviewer(images, night / "rejected")
rejected = reviewer.run()
```

Hidden filenames (including macOS `._` sidecars) are also excluded by the
reviewer. Display and filesystem errors appear inside the control window,
without native modal dialogs. A display error leaves Good/Reject disabled and
Retry available. Review completion keeps Back available until Quit is clicked.

Reject moves files; use a working copy of the night for review. Back restores a
rejected file during the same session. Refresh primary image collections after
reviewing, then recreate their filtered selections.

In isolated mode, `images`, `index`, `history`, `rejected`, and the return value
are available in the notebook, but Tk widgets such as `reject_button` belong to
the GUI process and cannot be configured from the notebook.
GUI actions such as `mark_reject()` must also be performed using the window's
buttons rather than by calling methods on the notebook-side object. Standard
`DS9Adapter` target settings are forwarded to the child. Custom adapters use
in-process mode by default, or explicitly pass `isolated=False` for GUI-level
development; this does not provide macOS kernel isolation.

Interrupting the notebook stops the child and restores its latest decision
checkpoint on `reviewer`; completed moves are not automatically undone. If the
GUI process fails, `run()` raises an error with worker diagnostics and restores
the latest checkpoint. A closed session cannot be run again; create another
`ImageReviewer` for the next review. The reviewer does not alter FITS contents.

## Quick start

Start with [Photometry Pipeline](docs/tutorials/Photometry_Pipeline.ipynb),
the notebook for the current optical calibration and photometry workflow.

The notebook covers:

1. Telescope, observation-field, and source setup; image collection and quality review.
2. FITS header correction, bias/dark/flat calibration, and cosmic-ray removal.
3. Image registration, stacking, local plate solving, and FWHM measurement.
4. Standard-star matching and generation and DS9 review of aperture/background regions.
5. Aperture photometry, per-filter zero points, and calibrated science-target magnitudes.

### Before running the notebook

- Install the environment and external tools described above. Open DS9 for the
  interactive image and region reviews, and configure Astrometry.net and its
  index files for local plate solving.
- Prepare local observation images and a compiled standard-star catalog. These
  data are not included in this repository.
- Update `data_root_dir` and `catalog_path` to your local paths. Check the
  telescope, observation fields, source coordinates, reference images, and
  processing parameters against your own observations.
- Use a working copy of the observation data: image rejection moves files, and
  later processing steps write or update working images and region files.

Run the notebook cells in order, completing the interactive reviews when
prompted. Additional tutorials and module notes are under
[`docs/tutorials/`](docs/tutorials/).

## Light curve binning

The [Light Curve Analysis Pipeline](docs/tutorials/Light_Curve_Analysis_Pipeline.ipynb)
notebook walks through calibration, standard-star zero points, time binning,
and reviewed time-series photometry. Set the observation and catalog paths
before running the example.

`LightCurvePlan` is the only public entry point: `LightCurvePlan.plan_light_curve`
builds the plan, `LightCurvePlan.edit_time_binning` opens the interactive rule
editor, `plan.preview()` draws the timelines, and `plan.write` /
`LightCurvePlan.read` round-trip the tables. Pass it the quality-reviewed
individual exposures before stacking. It accepts an `ImageFileCollection` or
`ImageCollectionGroup` and uses `ObservationField` to match FITS `FIELD` to each
requested source. The rule belongs to the source in `Sources` and can be set
whenever convenient. With no rule configured, each exposure makes its own bin.
One rule covers every filter; override a single filter with
`set_time_binning(rule, filter_name="Bessel_V")`. Bins and memberships carry a
`filter` column and bin numbers restart at zero inside each filter, so a plan
keeps one independent window series per band.

```python
import astropy.units as u
from astropy.time import Time

from photozpy.light_curve import LightCurvePlan, TimeBinning

# reviewed_images is the selected exposure collection from your workflow.
# sources is a Sources selection containing the variable sources to plan.
plan = LightCurvePlan.plan_light_curve(reviewed_images, sources=sources)
display(plan.summary, plan.groups, plan.preview())

one_source = sources[0]
origin = Time("2026-10-01T00:00:00", format="isot", scale="utc")
one_source.set_time_binning(TimeBinning.fixed(1 * u.hour, origin=origin))
plan = LightCurvePlan.plan_light_curve(reviewed_images, sources=sources)
display(plan.summary, plan.groups, plan.preview())

# An alternative with different widths and gaps between the windows.
one_source.set_time_binning(TimeBinning.intervals(
    starts=origin + [10, 80] * u.min,
    ends=origin + [45, 100] * u.min,
))
plan = LightCurvePlan.plan_light_curve(reviewed_images, sources=sources)
display(plan.summary, plan.groups, plan.preview())
```

Fixed widths are elapsed time. Fixed and manual windows include the start
and exclude the end. Assignment uses `DATE-OBS` or `MJD-OBS`, interpreted as
the exposure start, plus half of `EXPTIME`. If `TIMESYS` is absent and the
time scale is known, pass `default_time_scale="utc"` or the applicable scale.
`membership` flags shutter intervals that cross their assigned bin boundaries.
Explicit gaps leave exposures unassigned. `groups` reports the exposure count,
observed span, and spacing between exposure-time-weighted midpoints per filter.
The planner reads FITS headers and produces a plan for later stacking and photometry.

To try different rules interactively in Jupyter, display the editor for one
source. In **Manual intervals**, drag a box along the **Exposures** row and
release to add the interval, or enter UTC boundaries directly. Click a bar in
the lower row to inspect its bin. **Chart width** defaults to **Fit notebook**,
which drops the horizontal scrollbar; pick a pixel width for an exact size. The
Matplotlib canvas cannot be stretched with CSS without moving every drag by the
same factor, so in fit mode drag its bottom-right corner to set the exact cell
width. **Chart height** controls the height of the Matplotlib chart. In
**Manual intervals** the chart switches to a crosshair cursor so dense
exposures stay easy to aim at.
The editor enables plot interaction
automatically when `ipympl` is installed in the notebook environment.
The editor shows a static preview while the canvas initializes. If the browser
cannot load the canvas, **Manual intervals** opens an alternate timeline that
still supports dragging across the exposure marks. If the canvas appears but
doesn't respond to dragging, select **Use browser timeline**. Draw all your bins, click
**Download intervals** once, then use **Import intervals** to load them together
before clicking **Use this rule**.

```python
editor = LightCurvePlan.edit_time_binning(reviewed_images, sources=one_source)
display(editor.widget)
```

Clicking **Use this rule** stores the rule on the source: the shared default
while **Filter** is *All filters (linked)*, otherwise an override for that
filter only. **Apply to other filters** copies the current rule to every filter
and clears the per-filter overrides. Rerun the planner in a new cell to see the
new windows. Use
`plan.write(output_directory)` to save the plan tables as ECSV in a new
directory. The tables include the input file paths. Reload them with
`LightCurvePlan.read(output_directory)` from `photozpy.light_curve`.

Prepare the science images, generate and review the aperture and background
regions in DS9, then measure the occupied bins.

```python
bin_images = plan.prepare_bin_images(sources, root=analysis_dir)
# Run plate solving and FWHM measurement on bin_images before generating regions.
# Select Light for original single exposures and Master Light for bin stacks.
bin_regions = plan.prepare_regions(sources, root=analysis_dir, workers=4)
bin_regions.review()
curve = plan.measure_photometry(sources, root=analysis_dir)
display(curve[["source_id", "filter", "bin_id", "time", "magnitude", "magnitude_error"]])
```

To rerun photometry, call `measure_photometry(sources, root=analysis_dir)` on
the same plan. It reads the saved regions and review decisions for that plan.

Single-exposure bins return the original FITS. Multi-exposure bins write an
average stack using frames registered to the same field reference. A stack
needs its own FWHM. The photometry table uses the per-filter `MAGZP` and `MAGSYS`
already saved in the FITS headers. Each field and filter needs a common zero
point, magnitude system and exposure time because the instrumental magnitudes
use net counts. Error bars use the source measurement error, and the table
retains upper-limit and rejection flags.

## Documentation

Read the [online documentation](https://yong2sheng.github.io/photozpy/) or start
from the [Sphinx documentation source](docs/index.rst).

To build both languages locally, activate the photozpy Conda environment with
the editable package installed. Install `pandoc` in that environment for notebook
rendering, then run:

```bash
python -m pip install -r docs/requirements.txt
python docs/build.py docs/_build/html
python -m http.server --directory docs/_build/html 8000
```

Open http://localhost:8000. GitHub Actions builds the documentation on branch
pushes and pull requests into `develop`. With **GitHub Actions** selected as the
Pages source, successful builds on `develop` publish to GitHub Pages.

## Testing

Smoke test (used by the pre-push hook):

```bash
pytest -m smoke
```

Full test + coverage (HTML report will be written to `tests/coverage_report/`):

```bash
pytest --cov=photozpy --cov-report=term --cov-report=html:tests/coverage_report
```

## License

(TODO) Add license information here.
