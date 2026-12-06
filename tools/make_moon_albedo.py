"""Generate the 560x560 orthographic near-side Moon albedo texture (web/moon_albedo.png).

Source: NASA Scientific Visualization Studio CGI Moon Kit (ID 4720), Public Domain
(`lroc_color_poles_1k.jpg`, equirectangular projection, lon=0° center, North up).

Encoding:
- 560x560 8-bit grayscale ('L') PNG; pixels outside the unit lunar disk are 0.
- Physical lunar maria-to-highland linear reflectance contrast at zero phase is
  ~2.6-2.9x (Hapke/LRO WAC). The SVS JPG is already contrast-stretched in display
  space (p95/p05 ~ 2.46 in raw byte values; decoding with full 2.4 gamma would
  over-exaggerate contrast to ~6.8x). We therefore apply a gentle exponent (1.18)
  to the raw luminance to obtain physically faithful ~2.8x linear reflectance
  contrast, normalize the linear disk mean to LINEAR_MEAN (~0.48) so bright
  crater rays never clip below 1.0, and sRGB-encode to uint8 (disk mean ~184/255).
- Consumers (web/visuals.js and tools/render_wonderloom_figures.py) decode sRGB
  to linear and divide by the disk's linear mean so the disk-average albedo
  factor equals 1.0 exactly, adding zero artificial color tint or global
  brightness shift.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SOURCE = Path(
    "/Users/zhangjiajie/.gemini/antigravity-cli/brain/"
    "49adbe3a-f3a8-4c73-8965-30b328c1e624/scratch/lroc_color_poles_1k.jpg"
)
DEFAULT_OUT = ROOT / "web" / "moon_albedo.png"
SIZE = 560
CONTRAST_GAMMA = 1.18
TARGET_LINEAR_MEAN = 0.46  # keeps bright craters (< 1.0) unclipped; sRGB mean ~ 0.71


def encode_srgb(lin: np.ndarray) -> np.ndarray:
    v = np.clip(lin, 0.0, 1.0)
    return np.where(v <= 0.0031308, 12.92 * v, 1.055 * (v ** (1.0 / 2.4)) - 0.055)


def decode_srgb(u: np.ndarray) -> np.ndarray:
    v = np.clip(u, 0.0, 1.0)
    return np.where(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055) ** 2.4)


def build_orthographic_albedo(source_path: Path, size: int = SIZE) -> tuple[Image.Image, dict]:
    """Project equirectangular LRO map to a North-up near-side orthographic disk."""
    with Image.open(source_path) as img:
        rgb = np.asarray(img.convert("RGB"), dtype=np.float64) / 255.0

    # Achromatic luminance from the SVS CGI Moon Kit equirectangular map.
    lum_raw = 0.2126 * rgb[..., 0] + 0.7152 * rgb[..., 1] + 0.0722 * rgb[..., 2]
    h_src, w_src = lum_raw.shape

    # Match web/kernel.js pixelMap grid: pixel centers at ((p + 0.5)/size * 2 - 1).
    # px: left(-1, West) -> right(+1, East); py: top(0, North=+1) -> bottom(South=-1).
    coords = (np.arange(size, dtype=np.float64) + 0.5) / size * 2.0 - 1.0
    x_east, y_down = np.meshgrid(coords, coords)
    y_north = -y_down
    r2 = x_east * x_east + y_north * y_north
    mask = r2 <= 1.0

    z = np.zeros_like(r2)
    z[mask] = np.sqrt(np.maximum(0.0, 1.0 - r2[mask]))

    lat = np.arcsin(np.clip(y_north[mask], -1.0, 1.0))  # [-pi/2, +pi/2]
    lon = np.arctan2(x_east[mask], z[mask])             # [-pi/2, +pi/2]

    u = (0.5 + lon / (2.0 * np.pi)) * (w_src - 1.0)
    v = (0.5 - lat / np.pi) * (h_src - 1.0)

    sampled = np.clip(map_coordinates(lum_raw, [v, u], order=3, mode="nearest"), 0.0, 1.0)
    linear = sampled ** CONTRAST_GAMMA
    linear *= TARGET_LINEAR_MEAN / float(linear.mean())
    clipped_frac = float(np.mean(linear > 1.0))
    linear = np.clip(linear, 0.0, 1.0)

    encoded = encode_srgb(linear)
    # Quantize gently to 7-bit-equivalent steps? Keep full 8-bit precision (clean & smooth),
    # and store as single-channel 'L' PNG (0 outside disk).
    gray = np.zeros((size, size), dtype=np.uint8)
    gray[mask] = np.clip(np.rint(encoded * 255.0), 1, 255).astype(np.uint8)

    # Measure quantized linear statistics after sRGB round-trip.
    q_srgb = gray[mask].astype(np.float64) / 255.0
    q_lin = decode_srgb(q_srgb)
    p5, p50, p95, p99 = np.percentile(q_lin, [5, 50, 95, 99])
    stats = {
        "size": size,
        "srgb_mean": float(q_srgb.mean()),
        "srgb_mean_u8": float(q_srgb.mean() * 255.0),
        "linear_mean": float(q_lin.mean()),
        "linear_p05": float(p5),
        "linear_p50": float(p50),
        "linear_p95": float(p95),
        "linear_p99": float(p99),
        "linear_contrast_p95_p05": float(p95 / max(p5, 1e-6)),
        "clipped_fraction": clipped_frac,
    }
    return Image.fromarray(gray, mode="L"), stats


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--size", type=int, default=SIZE)
    args = parser.parse_args(argv)

    img, stats = build_orthographic_albedo(args.source, size=args.size)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    img.save(args.out, format="PNG", optimize=True, compress_level=9)
    size_kb = args.out.stat().st_size / 1024.0
    print(f"Wrote {args.out} ({size_kb:.1f} KiB)")
    for k, v in stats.items():
        print(f"  {k}: {v:.5f}" if isinstance(v, float) else f"  {k}: {v}")


if __name__ == "__main__":
    main()
