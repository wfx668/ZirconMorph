# -*- coding: utf-8 -*-
"""
ZirconMorph - automated zircon grain segmentation and morphometry.

Single source of truth. This file replaces all earlier test copies.

Changes relative to the original release:
  * ZirconAnalyzer.threshold_offset  - shifts the Otsu threshold (0 = original behaviour)
  * width/height are sorted (width <= height) to match Table 1
  * plot_results  - colorblind-safe palette, print-scaled line width, optional labels
  * plot_inset    - 1:1 crop with grain IDs taken from the CSV
  * dead code removed (enhanced_edge_detection, boundary_connection,
    multi_channel_fusion, watershed_segmentation)

Modes: "single" | "batch" | "sweep" | "figures"
"""

import os
import glob
import warnings

import cv2
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm

warnings.filterwarnings('ignore', category=RuntimeWarning)
plt.rcParams['axes.unicode_minus'] = False

# ==================== edit these two paths ====================
INPUT_PATH = "examples/xishan and nm"
OUTPUT_ROOT = "results"
# ==============================================================

MODE = "batch"          # "single" | "batch" | "sweep" | "figures"
DELTAS = [-20, -10, 0, 10, 20]
IMAGE_EXTS = ('.jpg', '.jpeg', '.png', '.bmp', '.tif', '.tiff')


class ZirconAnalyzer:
    def __init__(self):
        """Store the processing parameters; see the README for their meaning and defaults."""
        self.min_area = 50
        self.max_aspect_ratio = 6.0
        self.min_circularity = 0.25
        self.min_solidity = 0.65
        self.overlap = 300
        self.block_width_target = 2000
        self.position_tolerance = 20
        self.seed_ratio = 0.40
        self.kernel_size = 3
        self.large_object_threshold = 2000
        self.debug_mode = False
        self.threshold_offset = 0
        self.draw_labels = True

    # ------------------------------------------------------------------ utils
    def calculate_circularity(self, area, perimeter):
        """Return 4*pi*area/perimeter^2 (1.0 for a perfect circle)."""
        if perimeter > 0:
            return (4 * np.pi * area) / (perimeter ** 2)
        return 0

    # ---------------------------------------------------------- segmentation
    def optimized_edgefill_segmentation(self, image):
        """Multi-cue mask (Otsu + edge fill + dark particles + weak edges) -> watershed."""
        if len(image.shape) == 3:
            gray = cv2.cvtColor(image, cv2.COLOR_BGR2GRAY)
        else:
            gray = image.copy()
        clahe = cv2.createCLAHE(clipLimit=2.0, tileGridSize=(8, 8))
        gray_enhanced = clahe.apply(gray)

        otsu_val, _ = cv2.threshold(gray_enhanced, 0, 255,
                                    cv2.THRESH_BINARY + cv2.THRESH_OTSU)
        t = float(np.clip(otsu_val + self.threshold_offset, 1, 254))
        _, mask_brightness = cv2.threshold(gray_enhanced, t, 255, cv2.THRESH_BINARY_INV)

        edges = cv2.Canny(gray_enhanced, 50, 150)
        kernel = np.ones((self.kernel_size, self.kernel_size), np.uint8)
        edges_dilated = cv2.dilate(edges, kernel, iterations=1)
        mask_edgefill = np.zeros_like(gray)
        contours, _ = cv2.findContours(edges_dilated, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        cv2.drawContours(mask_edgefill, contours, -1, 255, -1)

        _, mask_dark = cv2.threshold(gray, 45, 255, cv2.THRESH_BINARY_INV)
        mask_dark = cv2.morphologyEx(mask_dark, cv2.MORPH_OPEN, kernel, iterations=1)

        blurred = cv2.GaussianBlur(gray_enhanced, (5, 5), 0)
        weak_edges = cv2.Canny(blurred, 10, 60)
        weak_edges_dilated = cv2.dilate(weak_edges, kernel, iterations=2)
        mask_weak_edgefill = np.zeros_like(gray)
        contours, _ = cv2.findContours(weak_edges_dilated, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        cv2.drawContours(mask_weak_edgefill, contours, -1, 255, -1)

        combined = mask_brightness
        for extra_mask in (mask_edgefill, mask_dark, mask_weak_edgefill):
            combined = cv2.bitwise_or(combined, extra_mask)

        morph = cv2.morphologyEx(combined, cv2.MORPH_CLOSE, kernel, iterations=1)
        morph = cv2.morphologyEx(morph, cv2.MORPH_OPEN, kernel, iterations=1)

        dist_transform = cv2.distanceTransform(morph, cv2.DIST_L2, 5)
        _, sure_fg = cv2.threshold(dist_transform,
                                   self.seed_ratio * dist_transform.max(), 255, 0)
        sure_fg = np.uint8(sure_fg)
        sure_bg = cv2.dilate(morph, kernel, iterations=2)
        unknown = cv2.subtract(sure_bg, sure_fg)
        _, markers = cv2.connectedComponents(sure_fg)
        markers = markers + 1
        markers[unknown == 255] = 0
        markers = cv2.watershed(image, markers)
        return markers

    def process_block(self, block, start_x=0):
        """Segment one image block, measure every watershed marker and return
                (features, contours-in-image-coordinates, markers)."""
        markers = self.optimized_edgefill_segmentation(block)
        block_features, block_contours = [], []
        for marker_id in np.unique(markers):
            if marker_id <= 1:
                continue
            mask = np.uint8(markers == marker_id) * 255
            contours, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
            if not contours:
                continue
            contour = max(contours, key=cv2.contourArea)
            area = cv2.contourArea(contour)
            if area < self.min_area:
                continue
            perimeter = cv2.arcLength(contour, True)
            circularity = self.calculate_circularity(area, perimeter)
            rect = cv2.minAreaRect(contour)
            (x, y), (w, h), angle = rect
            if w > h:
                w, h = h, w
            aspect_ratio = max(w, h) / min(w, h) if min(w, h) > 0 else 0
            if aspect_ratio > self.max_aspect_ratio and area < self.large_object_threshold:
                continue
            (circle_x, circle_y), radius = cv2.minEnclosingCircle(contour)
            hull = cv2.convexHull(contour)
            hull_area = cv2.contourArea(hull)
            solidity = area / hull_area if hull_area > 0 else 0
            if solidity < self.min_solidity and area < self.large_object_threshold:
                continue
            if circularity < self.min_circularity and area < self.large_object_threshold:
                continue
            M = cv2.moments(contour)
            cx = int(M["m10"] / M["m00"]) if M["m00"] != 0 else 0
            cy = int(M["m01"] / M["m00"]) if M["m00"] != 0 else 0
            if len(contour) >= 5:
                (ellipse_cx, ellipse_cy), (MA, ma), ellipse_angle = cv2.fitEllipse(contour)
                long_axis, short_axis = max(MA, ma), min(MA, ma)
            else:
                long_axis = short_axis = 0
            block_features.append({
                "area": area,
                "perimeter": perimeter,
                "center_x": start_x + cx,
                "center_y": cy,
                "width": w,
                "height": h,
                "aspect_ratio": aspect_ratio,
                "long_axis": long_axis,
                "short_axis": short_axis,
                "radius": radius,
                "solidity": solidity,
                "circularity": circularity,
                "angle": angle,
            })
            contour_global = contour.copy()
            contour_global[:, :, 0] += start_x
            block_contours.append(contour_global)
        return block_features, block_contours, markers

    def remove_duplicates(self, features, contours):
        """Drop grains detected twice in the overlap of neighbouring blocks:
                keep the largest candidate within ``position_tolerance`` pixels."""
        unique_features, unique_contours = [], []
        processed = set()
        order = sorted(range(len(features)), key=lambda i: features[i]['area'], reverse=True)
        for idx in order:
            if idx in processed:
                continue
            feat = features[idx]
            duplicates = []
            for j in range(len(features)):
                if j in processed or j == idx:
                    continue
                tolerance = self.position_tolerance
                if feat['area'] > self.large_object_threshold:
                    tolerance = self.position_tolerance * 1.5
                dist = np.sqrt((feat['center_x'] - features[j]['center_x']) ** 2 +
                               (feat['center_y'] - features[j]['center_y']) ** 2)
                if dist < tolerance:
                    duplicates.append(j)
                    processed.add(j)
            candidates = [idx] + duplicates
            best_idx = max(candidates, key=lambda i: features[i]['area'])
            unique_features.append(features[best_idx])
            unique_contours.append(contours[best_idx])
            processed.add(idx)
        return unique_features, unique_contours

    # --------------------------------------------------------------- plotting
    def plot_results(self, image, contours, features, base_name, output_dir,
                     draw_labels=None, inset_box=None):
        """Contour overlay + annotated result image (colorblind-safe, print-scaled width)."""
        if draw_labels is None:
            draw_labels = self.draw_labels
        os.makedirs(output_dir, exist_ok=True)
        h, w = image.shape[:2]
        thickness = max(3, int(round(max(h, w) / 1500.0)))

        contour_image = image.copy()
        cv2.drawContours(contour_image, contours, -1, (255, 0, 255), thickness)

        MAGENTA = (255, 0, 255)
        VERMILION = (0, 94, 213)          # #D55E00 in BGR
        font_scale = max(0.5, min(w, h) / 1800.0)

        for i, feat in enumerate(features):
            cx, cy = int(feat['center_x']), int(feat['center_y'])
            color = VERMILION if feat['area'] > self.large_object_threshold else MAGENTA
            r = max(5, thickness)
            cv2.circle(contour_image, (cx, cy), r, color, -1)
            if draw_labels:
                txt = f"#{i + 1}"
                org = (cx + r + 2, cy + int(font_scale * 12))
                cv2.putText(contour_image, txt, org, cv2.FONT_HERSHEY_SIMPLEX,
                            font_scale, (255, 255, 255), max(4, thickness), cv2.LINE_AA)
                cv2.putText(contour_image, txt, org, cv2.FONT_HERSHEY_SIMPLEX,
                            font_scale, (0, 0, 0), max(1, thickness // 4), cv2.LINE_AA)

        if inset_box is not None:
            x0, y0, x1, y1 = inset_box
            cv2.rectangle(contour_image, (x0, y0), (x1, y1), (0, 0, 0),
                          max(2, thickness // 3))

        contours_path = os.path.join(output_dir, f"{base_name}_contours.png")
        cv2.imwrite(contours_path, contour_image)

        banner_height = max(50, int(h * 0.04))
        banner = np.ones((banner_height, w, 3), dtype=np.uint8) * 255
        title = f"Zircon grain detection - {len(contours)} grains (large grains in vermillion)"
        ts = max(0.8, min(w, h) / 2500.0)
        tt = max(1, int(ts * 2))
        size = cv2.getTextSize(title, cv2.FONT_HERSHEY_SIMPLEX, ts, tt)[0]
        cv2.putText(banner, title, (max(10, (w - size[0]) // 2), (banner_height + size[1]) // 2),
                    cv2.FONT_HERSHEY_SIMPLEX, ts, (0, 0, 0), tt, cv2.LINE_AA)

        result_path = os.path.join(output_dir, f"{base_name}_result.png")
        cv2.imwrite(result_path, np.vstack([banner, contour_image]))
        print(f"Contour image saved to: {contours_path}")
        print(f"Result image saved to: {result_path}")
        return contours_path

    def plot_inset(self, image, contours, df, box, output_path,
                   font_scale=0.8, contour_thickness=3):
        """1:1 crop with contours and CSV grain IDs."""
        x0, y0, x1, y1 = box
        crop = image[y0:y1, x0:x1].copy()
        selected = []
        for i, c in enumerate(contours):
            xs, ys = c[:, 0, 0], c[:, 0, 1]
            if xs.max() < x0 or xs.min() > x1 or ys.max() < y0 or ys.min() > y1:
                continue
            cc = c.copy()
            cc[:, 0, 0] -= x0
            cc[:, 0, 1] -= y0
            selected.append((i, cc))

        for _, cc in selected:
            cv2.drawContours(crop, [cc], -1, (255, 0, 255), contour_thickness)

        occupied = []
        for i, cc in sorted(selected, key=lambda s: -cv2.contourArea(s[1])):
            m = cv2.moments(cc)
            if not m["m00"]:
                continue
            cx, cy = int(m["m10"] / m["m00"]), int(m["m01"] / m["m00"])
            bx, by, bw, bh = cv2.boundingRect(cc)
            txt = f"#{int(df.iloc[i]['id'])}"
            (tw, th), _ = cv2.getTextSize(txt, cv2.FONT_HERSHEY_SIMPLEX, font_scale, 2)
            cands = [(bx + bw + 6, by + bh // 2 + th // 2),
                     (bx, by - 6),
                     (bx, by + bh + th + 6),
                     (bx - tw - 6, by + bh // 2 + th // 2),
                     (cx - tw // 2, cy + th // 2)]
            chosen = None
            for ox, oy in cands:
                if ox < 4 or oy < th + 4 or ox + tw > crop.shape[1] - 4 or oy > crop.shape[0] - 4:
                    continue
                box = (ox, oy - th, ox + tw, oy)
                if any(not (box[2] < o[0] or box[0] > o[2] or box[3] < o[1] or box[1] > o[3]) for o in occupied):
                    continue
                chosen = (ox, oy, box)
                break
            if chosen is None:
                continue
            ox, oy, box = chosen
            occupied.append(box)
            cv2.putText(crop, txt, (ox, oy), cv2.FONT_HERSHEY_SIMPLEX, font_scale,
                        (255, 255, 255), 5, cv2.LINE_AA)
            cv2.putText(crop, txt, (ox, oy), cv2.FONT_HERSHEY_SIMPLEX, font_scale,
                        (0, 0, 0), 2, cv2.LINE_AA)

        cv2.imwrite(output_path, crop)
        print(f"Inset saved to: {output_path} ({crop.shape[1]}x{crop.shape[0]}, "
              f"{len(selected)} grains)")
        return output_path

    def plot_statistics(self, df, base_name, output_dir):
        """Write the four-panel histogram and the area-circularity scatter."""
        if df.empty:
            return
        os.makedirs(output_dir, exist_ok=True)

        plt.figure(figsize=(15, 12))
        plt.subplot(221)
        sns.histplot(df['area'], bins=30, kde=True, color='skyblue')
        plt.axvline(self.large_object_threshold, color='r', linestyle='--',
                    label=f'Large grain threshold ({self.large_object_threshold})')
        plt.title('Grain area distribution')
        plt.xlabel('Area (pixels)')
        plt.ylabel('Count')
        plt.legend()

        plt.subplot(222)
        sns.histplot(df['circularity'], bins=30, kde=True, color='salmon')
        plt.title('Circularity distribution')
        plt.xlabel('Circularity')
        plt.ylabel('Count')

        plt.subplot(223)
        sns.histplot(df['aspect_ratio'], bins=30, kde=True, color='lightgreen')
        plt.title('Aspect ratio distribution')
        plt.xlabel('Aspect ratio')
        plt.ylabel('Count')

        plt.subplot(224)
        sns.histplot(df['solidity'], bins=30, kde=True, color='gold')
        plt.title('Solidity distribution')
        plt.xlabel('Solidity')
        plt.ylabel('Count')

        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, f"{base_name}_statistics.png"),
                    dpi=300, bbox_inches='tight')
        plt.close()

        plt.figure(figsize=(10, 6))
        plt.scatter(df['area'], df['circularity'], alpha=0.6,
                    c=df['solidity'], cmap='viridis')
        plt.axvline(self.large_object_threshold, color='r', linestyle='--',
                    label=f'Large grain threshold ({self.large_object_threshold})')
        plt.colorbar(label='Solidity')
        plt.title('Grain area vs circularity')
        plt.xlabel('Area (pixels)')
        plt.ylabel('Circularity')
        plt.grid(True, alpha=0.3)
        plt.savefig(os.path.join(output_dir, f"{base_name}_area_vs_circularity.png"),
                    dpi=300, bbox_inches='tight')
        plt.close()

    # ---------------------------------------------------------------- analysis
    def analyze_zircon(self, image_path, output_dir="zircon_results",
                       make_stats=True, make_csv=True):
        """Run the full pipeline for one image and write CSV, overlay and plots.
        
                Returns (contours, dataframe). All files are written under ``output_dir``."""
        if not os.path.exists(image_path):
            raise FileNotFoundError(f"Cannot read image: {image_path}")
        print(f"Analyzing image: {image_path}")
        image = cv2.imread(image_path)
        if image is None:
            raise ValueError(f"Cannot decode image: {image_path}")
        height, width = image.shape[:2]
        print(f"Image size: {width}x{height} pixels")

        all_features, all_contours = [], []
        if width > self.block_width_target:
            num_blocks = max(1, int(np.ceil(width / self.block_width_target)))
            actual_block_width = width // num_blocks
            print(f"Splitting image into {num_blocks} blocks, each ~{actual_block_width} pixels wide")
            progress_bar = tqdm(total=num_blocks, desc="Processing blocks", unit="block")
            for i in range(num_blocks):
                start_x = max(0, i * actual_block_width - self.overlap)
                end_x = min(width, (i + 1) * actual_block_width + self.overlap)
                if end_x <= start_x:
                    progress_bar.update(1)
                    continue
                block = image[:, start_x:end_x].copy()
                block_features, block_contours, mask = self.process_block(block, start_x)
                all_features.extend(block_features)
                all_contours.extend(block_contours)
                progress_bar.update(1)
            progress_bar.close()
        else:
            all_features, all_contours, mask = self.process_block(image)

        if all_features:
            print("Performing duplicate removal...")
            all_features, all_contours = self.remove_duplicates(all_features, all_contours)
            print(f"After deduplication: {len(all_features)} grains")

        if all_features:
            contour_df = pd.DataFrame(all_features)
            contour_df.insert(0, 'id', range(1, len(all_features) + 1))
            contour_df['is_large'] = contour_df['area'] > self.large_object_threshold
        else:
            contour_df = pd.DataFrame()
            print("No valid grains detected")

        base_name = os.path.splitext(os.path.basename(image_path))[0]
        if all_contours:
            self.plot_results(image, all_contours, all_features, base_name, output_dir)

        # CSV is always written (one run = contours + numbers + figures)
        if not contour_df.empty and make_csv:
            csv_path = os.path.join(output_dir, f"{base_name}_data.csv")
            contour_df.to_csv(csv_path, index=False)
            print(f"Grain data saved to: {csv_path}")
        if not contour_df.empty and make_stats:
            self.plot_statistics(contour_df, base_name, output_dir)

        return all_contours, contour_df

    # ----------------------------------------------------------------- batch
    def batch_analyze(self, input_folder, output_root="batch_results", extensions=IMAGE_EXTS):
        """Process every image in ``input_folder`` into its own subfolder."""
        if not os.path.isdir(input_folder):
            raise NotADirectoryError(f"Input folder does not exist: {input_folder}")
        files = []
        for ext in extensions:
            files.extend(glob.glob(os.path.join(input_folder, f"*{ext}")))
            files.extend(glob.glob(os.path.join(input_folder, f"*{ext.upper()}")))
        files = sorted(set(files))
        if not files:
            print(f"No image files found in {input_folder}")
            return
        print(f"Found {len(files)} images. Starting batch processing...")
        for idx, img_path in enumerate(files, 1):
            base_name = os.path.splitext(os.path.basename(img_path))[0]
            out_dir = os.path.join(output_root, base_name)
            print(f"\n[{idx}/{len(files)}] Processing {base_name} -> {out_dir}")
            try:
                self.analyze_zircon(img_path, output_dir=out_dir)
            except Exception as exc:
                print(f"Error processing {img_path}: {exc}")


def collect_images(path):
    """Return the image files under a path (single file or folder)."""
    if os.path.isfile(path):
        return [path]
    files = []
    for ext in IMAGE_EXTS:
        files.extend(glob.glob(os.path.join(path, f"*{ext}")))
        files.extend(glob.glob(os.path.join(path, f"*{ext.upper()}")))
    return sorted(set(files))


def run_threshold_sweep(analyzer, input_path, out_root, deltas):
    """Re-run the analysis for several Otsu offsets and summarise the medians."""
    os.makedirs(out_root, exist_ok=True)
    images = collect_images(input_path)
    if not images:
        print("No images found:", input_path)
        return None
    rows = []
    pbar = tqdm(total=len(images) * len(deltas), desc="Sweep", unit="run")
    for img_path in images:
        base = os.path.splitext(os.path.basename(img_path))[0]
        for d in deltas:
            analyzer.threshold_offset = d
            out_dir = os.path.join(out_root, f"d{d:+03d}", base)
            try:
                _, df = analyzer.analyze_zircon(img_path, output_dir=out_dir, make_stats=False)
            except Exception as exc:
                print(f"[ERROR] {base} d={d:+d}: {exc}")
                df = pd.DataFrame()
            rows.append({"image": base, "delta": d, "n": len(df),
                         "area_med": df["area"].median() if len(df) else np.nan,
                         "circ_med": df["circularity"].median() if len(df) else np.nan,
                         "ar_med": df["aspect_ratio"].median() if len(df) else np.nan})
            print(f"--- {base}  delta={d:+d}  N={len(df)}")
            pbar.update(1)
    pbar.close()
    analyzer.threshold_offset = 0
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(out_root, "sweep_summary.csv"), index=False)
    print(res.pivot(index="image", columns="delta", values="n"))
    return res


def run_figures(analyzer, input_path, out_root):
    """Full strip (no labels) + 1:1 inset with IDs, for each image."""
    os.makedirs(out_root, exist_ok=True)
    analyzer.draw_labels = True
    for img_path in collect_images(input_path):
        base = os.path.splitext(os.path.basename(img_path))[0]
        out_dir = os.path.join(out_root, base)
        contours, df = analyzer.analyze_zircon(img_path, output_dir=out_dir, make_stats=True)
        image = cv2.imread(img_path)
        if not contours:
            continue
        h, w = image.shape[:2]
        bw, bh = int(min(1800, w * 0.18)), int(min(900, h * 0.90))
        x0 = int((w - bw) * 0.30)
        y0 = int(h * 0.03)
        analyzer.plot_results(image, contours, df.to_dict("records"), f"{base}_full",
                              out_dir, draw_labels=False, inset_box=(x0, y0, x0 + bw, y0 + bh))
        analyzer.plot_inset(image, contours, df, (x0, y0, x0 + bw, y0 + bh),
                            os.path.join(out_dir, f"{base}_inset.png"),
                            font_scale=1.6, contour_thickness=5)


if __name__ == "__main__":
    analyzer = ZirconAnalyzer()
    analyzer.min_area = 50
    analyzer.max_aspect_ratio = 6.0
    analyzer.min_circularity = 0.25
    analyzer.min_solidity = 0.65
    analyzer.seed_ratio = 0.40          # 0.40 = final setting used in the manuscript
    analyzer.large_object_threshold = 2500
    analyzer.debug_mode = False

    if MODE == "single":
        analyzer.analyze_zircon(INPUT_PATH, OUTPUT_ROOT)
    elif MODE == "batch":
        analyzer.batch_analyze(INPUT_PATH, OUTPUT_ROOT)
    elif MODE == "sweep":
        run_threshold_sweep(analyzer, INPUT_PATH, OUTPUT_ROOT, DELTAS)
    elif MODE == "figures":
        run_figures(analyzer, INPUT_PATH, OUTPUT_ROOT)
    else:
        print(f"Unknown MODE: {MODE}")
