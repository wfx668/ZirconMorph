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
```

## Quick test
Example images are provided in the examples/xishan and nm/ folder (four images: Xishan‑1.jpg, Xishan‑2.jpg, Namibia‑1.png, Namibia‑2.png). To test the software:

1. Launch Jupyter Notebook:
```bash
jupyter notebook
```

2. Open ZirconMorph.ipynb.
3. In the first cell, modify the input_path variable to point to the example folder, e.g.:
```python
input_path = r"examples/xishan and nm"   # change to your actual path
```
4. Run all cells (Cell → Run All).
The software will process all images in that folder and save results in the batch_results/ folder.
Alternatively, you can use the notebook in single‑image mode by setting input_path to a specific image file.

## Usage
The notebook ZirconMorph.ipynb contains the complete analysis pipeline. You can either:
Use default paths: The notebook may have preset default folders (check the first cell). Modify as needed.
Batch processing: Set input_path to a folder containing multiple JPG/PNG images. The notebook will automatically process all images and create a subfolder for each image inside batch_results/.
Programmatic use: The code is contained within the notebook; you can copy relevant functions into your own scripts if desired.

## Input image requirements
Format: JPG or PNG
Recommended: transmitted‑light, clean background, non‑clustered grains
File naming: any alphanumeric identifier (e.g., Xishan-1.jpg)

## Output files
For each input image, the software generates:
*_contours.jpg – zircon grains outlined in green with unique IDs and area labels
*_data.csv – table of 13 morphological features (area, perimeter, centroid, axes, aspect ratio, circularity, solidity, orientation angle, etc.)
*_statistics.png – histograms of area, circularity, aspect ratio, solidity
*_area_vs_circularity.png – scatter plot of area vs. circularity

## Key adjustable parameters (inside the notebook)
You can modify the following parameters in the ZirconAnalyzer class instance (e.g., before calling analyze_zircon):
min_area – minimum grain area (default 50)
max_aspect_ratio – maximum aspect ratio (default 6.0)
min_circularity – minimum circularity (default 0.25)
min_solidity – minimum solidity (default 0.65)
large_object_threshold – threshold for large grain detection (default 2500)
debug_mode – set to False to disable intermediate debug images

## Repository contents
ZirconMorph.ipynb – main Jupyter notebook
requirements.txt – Python dependencies
examples/xishan and nm/ – example images (four zircon images)
LICENSE – MIT license
README.md – this file

## License
This project is licensed under the MIT License – see the LICENSE file for details.

## Citation
If you use ZirconMorph in your research, please cite the corresponding paper (details will be added after publication).

## Note: 
The folder name contains spaces; if you encounter issues, rename the folder without spaces and update the path accordingly.




