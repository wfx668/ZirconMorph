# ZirconMorph

**ZirconMorph** is an open‑source Python tool for fully automated morphological analysis of non‑clustered zircon grains from transmitted‑light images. It integrates multi‑channel fusion and watershed segmentation to detect grain boundaries and extracts 13 morphological features (area, perimeter, aspect ratio, circularity, solidity, etc.) without requiring user‑defined parameters.

## Requirements

- Python 3.7 or later
- Dependencies listed in `requirements.txt`

## Installation

Clone the repository and install the required packages:

```bash
git clone https://github.com/wfx668/ZirconMorph.git
cd ZirconMorph
pip install -r requirements.txt

Quick test
A sample image (sample_zircon.jpg) is provided in the examples/ folder. To test the software, run:
python zirconmorph.py --input examples/sample_zircon.jpg --output test_results
After execution, check the test_results folder for output files (contour image, CSV table, and plots).

Usage
Process a single image:
python zirconmorph.py --input /path/to/your/image.jpg --output /path/to/output
Process multiple images in a folder:
python zirconmorph.py --input /path/to/images_folder --output /path/to/output --batch

Input image requirements
Format: JPG or PNG
Recommended: transmitted‑light, clean background, non‑clustered grains
File naming: any alphanumeric identifier (e.g., Xishan-1.jpg)

Output files
For each input image, the software generates:
*_contours.jpg – zircon grains outlined in green with unique IDs
*_data.csv – table of 13 morphological features (area, perimeter, centroid, axes, aspect ratio, circularity, solidity, orientation angle, etc.)
*_statistics.png – histograms of area, circularity, aspect ratio, solidity
*_area_vs_circularity.png – scatter plot

Repository contents
zirconmorph.py – main script
requirements.txt – Python dependencies
examples/ – sample image for quick test
LICENSE – MIT license

License
This project is licensed under the MIT License – see the LICENSE file for details.

Citation
If you use ZirconMorph in your research, please cite the corresponding paper (details will be added after publication).







