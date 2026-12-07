# ZirconMorph

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24939769.svg)](https://doi.org/10.5281/zenodo.24939769)


**ZirconMorph** is an open-source Python tool for fully automated morphological
analysis of non-clustered zircon grains from transmitted-light images. It combines
multi-cue binarisation, marker-controlled watershed segmentation and tiled
processing to separate touching grains and returns 13 morphological parameters
for every grain, without user-defined per-image tuning.

This repository accompanies the manuscript:

> Wang, F.-X., Wang, M., Qiu, L., Yan, D.-P., Qiu, J.-T. *ZirconMorph: An automated
> image analysis workflow for extracting morphological parameters from non-clustered
> zircon grains.* (submitted)

## Requirements

- Python 3.10 or later (tested on 3.13)
- Dependencies are pinned in `requirements.txt`

## Installation

```bash
git clone https://github.com/wfx668/ZirconMorph.git
cd ZirconMorph
pip install -r requirements.txt
```

## Quick start

### Option A — script

1. Put your images in a folder (JPG or PNG).
2. Open `ZirconMorph.py` and set the two paths at the top of the file:

```python
INPUT_PATH  = r"examples/xishan and nm"   # folder with images, or a single image
OUTPUT_ROOT = r"results"
MODE        = "batch"                     # "single" | "batch" | "sweep" | "figures"
```

3. Run:

```bash
python ZirconMorph.py
```

Results are written to `OUTPUT_ROOT/<image_name>/`.

### Option B — notebook

Launch Jupyter and open `ZirconMorph.ipynb`, set `input_path` in the first cell
and run all cells. The notebook walks through the same pipeline step by step and
is the recommended starting point for exploring the parameters.

## Output files

For each input image the software writes:

| File | Content |
|---|---|
| `<name>_data.csv` | 13 morphological parameters per grain |
| `<name>_contours.png` | grain outlines in **magenta**; grains above the large-object threshold are marked in vermillion |
| `<name>_statistics.png` | histograms of area, circularity, aspect ratio and solidity |
| `<name>_area_vs_circularity.png` | scatter plot of area against circularity |

### Parameters reported in the CSV

`area`, `perimeter`, `center_x`, `center_y`, `width`, `height`, `aspect_ratio`,
`long_axis`, `short_axis`, `radius`, `solidity`, `circularity`, `angle`

## Input image requirements

- Format: JPG, PNG, TIFF or BMP
- Transmitted-light images of zircon separates on a polished mount
- Grains may touch or overlap; heavily clustered mounts are not supported
- Any file name; the image name is reused for the outputs

## Parameters

The defaults in `ZirconAnalyzer` reproduce the published analysis:

| Parameter | Default | Meaning |
|---|---|---|
| `seed_ratio` | **0.40** | distance-transform seeding threshold (fraction of the maximum distance) |
| `threshold_offset` | 0 | Otsu offset in grey levels (the sensitivity sweep uses −20 … +20) |
| `min_area` | 50 | minimum grain area in px² |
| `max_aspect_ratio` | 6.0 | upper aspect ratio for grains below the large-object threshold |
| `min_circularity` | 0.25 | lower circularity for grains below the large-object threshold |
| `min_solidity` | 0.65 | lower solidity for grains below the large-object threshold |
| `large_object_threshold` | 2500 | area above which shape filters are relaxed (px²) |

> **Reproducing the paper:** keep `seed_ratio = 0.40`. With any other value the
> grain counts change (see the sensitivity analysis in the manuscript).

## Validation

The software was validated on four mounts: Beijing Xishan (magmatic and
metamorphic zircon) and Namibia (detrital zircon). Count agreement with manual
reference counts is 95.2–99.2%, and grain counts change by at most 1.7% when the
binarisation threshold is shifted by ±20 grey levels.

## License

Released under the MIT License — see [LICENSE](LICENSE).

## Citation

## Citation

If you use ZirconMorph in your research, please cite the paper above and the
archived code release:

Wang, F.-X., Wang, M., Qiu, L., Yan, D.-P., Qiu, J.-T. (2025). ZirconMorph (v1.0).
Zenodo. https://doi.org/10.5281/zenodo.24939769
