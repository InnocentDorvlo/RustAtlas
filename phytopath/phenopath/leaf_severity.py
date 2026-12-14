"""
Module 5A: Quantitative Leaf Disease & Histochemical Image Phenotyping.

Replaces subjective 0-4 / 0-9 visual scoring with reproducible pixel-level
HSV/RGB segmentation (pure numpy + Pillow + scipy.ndimage; zero OpenCV dependency):
  - Modes:
      * 'rust'          : Orange/brown uredinial pustules (leaf/stripe/stem rust) + chlorotic halo
      * 'mildew'        : Bright whitish powdery mildew colonies on green leaf
      * 'necrosis'      : Dark brown/tan necrotic blight / bacterial speck / HR cell-death lesions
      * 'dab_stain'     : Brown DAB H2O2 reactive oxygen species staining
      * 'trypan_blue'   : Blue trypan-blue fungal hyphae / cell death staining
  - Outputs exact % diseased leaf area, discrete pustule/lesion count, mean lesion
    size (px), standardized 0-9 severity score, and an annotated QC overlay PNG.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage


def _rgb_to_hsv_np(rgb: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized RGB [0..255] -> HSV (H in [0..360), S in [0..1], V in [0..1])."""
    arr = rgb.astype(np.float32) / 255.0
    r, g, b = arr[..., 0], arr[..., 1], arr[..., 2]
    cmax = np.maximum(np.maximum(r, g), b)
    cmin = np.minimum(np.minimum(r, g), b)
    delta = cmax - cmin

    h = np.zeros_like(cmax)
    mask = delta > 1e-6
    r_m = mask & (cmax == r)
    g_m = mask & (cmax == g)
    b_m = mask & (cmax == b)
    h[r_m] = (60.0 * (((g[r_m] - b[r_m]) / delta[r_m]) % 6.0))
    h[g_m] = (60.0 * (((b[g_m] - r[g_m]) / delta[g_m]) + 2.0))
    h[b_m] = (60.0 * (((r[b_m] - g[b_m]) / delta[b_m]) + 4.0))

    s = np.where(cmax > 1e-6, delta / np.maximum(cmax, 1e-6), 0.0)
    v = cmax
    return h, s, v


def _pct_to_0_9_scale(pct: float) -> int:
    """Map % infected leaf area to standard cereal/crop 0-9 severity scale."""
    bins = [0.1, 1.0, 5.0, 10.0, 20.0, 35.0, 50.0, 70.0, 85.0]
    for idx, b in enumerate(bins):
        if pct < b:
            return idx
    return 9


def quantify_leaf_disease(
    image_path: str | Path,
    mode: str = "rust",
    bg_mode: str = "auto",
    min_lesion_px: int = 8,
    overlay_out: str | Path | None = None,
) -> Dict[str, object]:
    """Segment leaf area and disease symptoms from an RGB leaf image."""
    img = Image.open(image_path).convert("RGB")
    rgb = np.asarray(img)
    h, s, v = _rgb_to_hsv_np(rgb)

    # 1. Foreground leaf mask (excludes pure white/gray/black scanner backgrounds)
    if bg_mode == "dark":
        leaf_mask = v > 0.14
    elif bg_mode == "white":
        leaf_mask = ~((v > 0.88) & (s < 0.12))
    else:
        # Auto: exclude very dark OR neutral bright background pixels
        is_bg = (v < 0.10) | ((v > 0.90) & (s < 0.10))
        leaf_mask = ~is_bg

    # Fill holes inside leaf so internal bright mildew/necrosis stays inside leaf_mask
    leaf_mask = ndimage.binary_fill_holes(leaf_mask)
    leaf_px = int(leaf_mask.sum())
    if leaf_px == 0:
        raise ValueError(f"No foreground leaf detected in {image_path}.")

    # 2. Mode-specific disease / stain pixel segmentation
    if mode == "rust":
        # Orange/rusty-brown uredinia (hue 8..46 deg, saturated)
        disease_raw = leaf_mask & (h >= 6.0) & (h <= 46.0) & (s >= 0.35) & (v >= 0.25)
        chlorosis_mask = leaf_mask & (~disease_raw) & (h > 46.0) & (h <= 66.0) & (s >= 0.30) & (v >= 0.45)
    elif mode == "mildew":
        # Powdery white/light-gray colonies inside leaf contour
        disease_raw = leaf_mask & (s <= 0.22) & (v >= 0.68)
        chlorosis_mask = leaf_mask & (~disease_raw) & (h >= 45.0) & (h <= 68.0) & (s >= 0.30)
    elif mode == "necrosis":
        # Dark brown/tan necrotic blight / HR lesions
        disease_raw = leaf_mask & (h >= 10.0) & (h <= 45.0) & (s >= 0.20) & (v >= 0.12) & (v <= 0.58)
        chlorosis_mask = leaf_mask & (~disease_raw) & (h > 45.0) & (h <= 66.0) & (s >= 0.30)
    elif mode == "dab_stain":
        # Reddish-brown DAB H2O2 precipitate
        disease_raw = leaf_mask & (h >= 5.0) & (h <= 38.0) & (s >= 0.30) & (v <= 0.65)
        chlorosis_mask = np.zeros_like(leaf_mask)
    elif mode == "trypan_blue":
        # Blue stained hyphae / dead cells
        disease_raw = leaf_mask & (h >= 190.0) & (h <= 255.0) & (s >= 0.25) & (v >= 0.15)
        chlorosis_mask = np.zeros_like(leaf_mask)
    else:
        raise ValueError(f"Unsupported mode: {mode}")

    # Connected component filtering to remove single-pixel noise
    labeled, n_raw = ndimage.label(disease_raw)
    lesion_sizes: List[int] = []
    clean_disease = np.zeros_like(disease_raw)
    if n_raw > 0:
        counts = np.bincount(labeled.ravel())
        for comp_id in range(1, n_raw + 1):
            sz = int(counts[comp_id])
            if sz >= min_lesion_px:
                clean_disease |= labeled == comp_id
                lesion_sizes.append(sz)

    disease_px = int(clean_disease.sum())
    chlorosis_px = int(chlorosis_mask.sum())
    severity_pct = round(100.0 * disease_px / leaf_px, 3)
    chlorosis_pct = round(100.0 * chlorosis_px / leaf_px, 3)
    total_affected_pct = round(100.0 * (disease_px + chlorosis_px) / leaf_px, 3)

    # Optional visual QC overlay PNG
    if overlay_out is not None:
        overlay = rgb.copy()
        # Highlight detected lesions in vivid magenta, chlorosis in gold
        overlay[clean_disease] = np.array([235, 30, 120], dtype=np.uint8)
        overlay[chlorosis_mask] = np.array([250, 204, 21], dtype=np.uint8)
        combined = np.concatenate([rgb, overlay], axis=1)
        out_p = Path(overlay_out)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        Image.fromarray(combined).save(out_p)

    return {
        "image": str(image_path),
        "mode": mode,
        "leaf_area_px": leaf_px,
        "disease_area_px": disease_px,
        "disease_severity_pct": severity_pct,
        "chlorosis_pct": chlorosis_pct,
        "total_affected_pct": total_affected_pct,
        "lesion_or_pustule_count": len(lesion_sizes),
        "mean_lesion_px": round(float(np.mean(lesion_sizes)), 2) if lesion_sizes else 0.0,
        "severity_scale_0_9": _pct_to_0_9_scale(severity_pct),
    }
