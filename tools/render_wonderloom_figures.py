"""Generate ordinary-reader-friendly Chinese figures for Wonderloom (figures/wonderloom/).

Run from the repository root:
    PYTHONPATH=. python tools/render_wonderloom_figures.py

Produces 5 reproducible PNGs directly from the production `eclipse` solver and
the NASA LRO orthographic albedo map (`web/moon_albedo.png`):
  1. umbrelume-hero-moon.png        Borderless deep-space hero Moon (spherical texture)
  2. umbrelume-geometry-zh.png      Chinese optical principle schematic (Sun->Earth->Moon)
  3. umbrelume-ozone-compare-zh.png Ozone 0 DU vs 300 DU Moon + umbra-edge spectrum
  4. umbrelume-aerosol-compare-zh.png 3-up aerosol Moon strip + radial brightness ratio
  5. umbrelume-shadow-profile-zh.png  Chinese shadow profile + bordered color strips
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Wedge
import numpy as np
from PIL import Image

from eclipse.aerosol import AerosolColumn
from eclipse.atmosphere import Atmosphere, EARTH_RADIUS_M
from eclipse.color import (
    encode_srgb,
    finish_display,
    linear_display_rgb,
    relative_photopic,
)
from eclipse.transport import Geometry, MOON_RADIUS_M, simulate

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "figures" / "wonderloom"
ALBEDO_PATH = ROOT / "web" / "moon_albedo.png"

# Warm editorial palette harmonized with Wonderloom prose
PAPER_BG = "#fbfaf7"
CARD_BG = "#f3f0e8"
SPACE_BG = "#060915"
SPACE_RGB = np.array([6 / 255.0, 9 / 255.0, 21 / 255.0])
INK = "#1d232c"
MUTED = "#596371"
RULE = "#dad6cc"
COPPER = "#b94a22"
OZONE_BLUE = "#266db2"
AMBER = "#d27d23"
DEEP_CRIMSON = "#7f1f1a"
MOL_TEAL = "#257b78"

ZH_RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["PingFang SC", "Hiragino Sans GB", "Heiti SC", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "font.size": 10.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": PAPER_BG,
    "axes.facecolor": PAPER_BG,
    "savefig.facecolor": PAPER_BG,
    "axes.edgecolor": "#b9b4a8",
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
}


def decode_srgb(u: np.ndarray) -> np.ndarray:
    v = np.clip(u, 0.0, 1.0)
    return np.where(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055) ** 2.4)


def load_moon_albedo(size: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load web/moon_albedo.png and return (albedo_factor, limb_factor, soft_alpha).

    - albedo_factor: linear relative reflectance with disk average == 1.0.
    - limb_factor: physical lunar regolith Lommel-Seeliger + mild roughness
      (0.84 + 0.16 * mu**0.55) so the sphere looks subtly 3D without fake
      Lambertian edge darkening.
    - soft_alpha: anti-aliased 1-pixel edge mask in [0, 1].
    """
    with Image.open(ALBEDO_PATH) as img:
        if img.size != (size, size):
            img = img.resize((size, size), Image.Resampling.LANCZOS)
        arr = np.asarray(img.convert("L"), dtype=np.float64) / 255.0

    coords = (np.arange(size, dtype=np.float64) + 0.5) / size * 2.0 - 1.0
    xx, yy = np.meshgrid(coords, coords)
    r_disk = np.hypot(xx, yy)
    inside = r_disk <= 1.0

    lin = decode_srgb(arr)
    disk_mean = float(lin[inside].mean())
    albedo_factor = np.zeros_like(lin)
    albedo_factor[inside] = lin[inside] / disk_mean

    mu = np.sqrt(np.maximum(0.0, 1.0 - np.minimum(r_disk, 1.0) ** 2))
    limb_factor = np.zeros_like(lin)
    limb_factor[inside] = 0.84 + 0.16 * (mu[inside] ** 0.55)

    # Anti-aliased ~1.2 px edge feather on the outer rim for crisp high-res figures
    px_width = 2.0 / size
    soft_alpha = np.clip((1.0 - r_disk) / (1.1 * px_width) + 0.5, 0.0, 1.0)
    return albedo_factor, limb_factor, soft_alpha


def render_spherical_moon(
    radius_m: np.ndarray,
    linear_rgb: np.ndarray,
    *,
    moon_offset_m: float = 2_860_000.0,
    exposure_stops: float = 9.8,
    size: int = 560,
    padding: float = 1.08,
    bg_rgb: np.ndarray = SPACE_RGB,
    albedo_cache: dict | None = None,
) -> np.ndarray:
    """Render an eclipsed Moon with spherical LRO albedo & regolith limb profile."""
    disk_px = int(round(size / padding))
    if albedo_cache is not None and disk_px in albedo_cache:
        albedo_f, limb_f, soft_alpha = albedo_cache[disk_px]
    else:
        albedo_f, limb_f, soft_alpha = load_moon_albedo(disk_px)
        if albedo_cache is not None:
            albedo_cache[disk_px] = (albedo_f, limb_f, soft_alpha)

    # Sample shadow-plane linear RGB on the exact disk grid
    coords = (np.arange(disk_px, dtype=np.float64) + 0.5) / disk_px * 2.0 - 1.0
    dx = coords * MOON_RADIUS_M
    xx, yy = np.meshgrid(dx, dx)
    r_shadow = np.hypot(xx + moon_offset_m, yy)
    illum = np.stack(
        [np.interp(r_shadow, radius_m, linear_rgb[:, c]) for c in range(3)],
        axis=-1,
    )
    # Apply physical albedo * lunar regolith limb profile BEFORE exposure & soft shoulder
    surf_linear = np.maximum(0.0, illum * (albedo_f * limb_f)[..., None]) * (2.0 ** exposure_stops)
    # Hue-preserving strictly monotonic highlight shoulder above 0.60 so lunar maria
    # texture is never mathematically cancelled out on bright limbs (e.g. 0 DU)
    peak = np.max(surf_linear, axis=-1, keepdims=True)
    t = np.maximum(0.0, peak - 0.60) / 1.4
    out_peak = np.where(peak > 0.60, 0.60 + 0.40 * t / (1.0 + t), peak)
    scale = np.where(peak > 0.60, out_peak / np.maximum(peak, 1e-30), 1.0)
    disk_srgb = encode_srgb(np.clip(surf_linear * scale, 0.0, 1.0))

    # Composite onto deep-space background with anti-aliased edge
    canvas = np.broadcast_to(bg_rgb, (size, size, 3)).copy()
    pad0 = (size - disk_px) // 2
    sub = canvas[pad0 : pad0 + disk_px, pad0 : pad0 + disk_px]
    a = soft_alpha[..., None]
    # Alpha blend in linear space for clean halo-free limb antialiasing
    bg_lin = decode_srgb(sub)
    fg_lin = decode_srgb(disk_srgb)
    comp = encode_srgb(fg_lin * a + bg_lin * (1.0 - a))
    canvas[pad0 : pad0 + disk_px, pad0 : pad0 + disk_px] = comp
    return canvas


def wavelength_to_srgb(wl_nm: np.ndarray) -> np.ndarray:
    """Approximate vivid visible spectrum RGB for x-axis rainbow reference strips."""
    w = np.asarray(wl_nm, dtype=float)
    r = np.zeros_like(w)
    g = np.zeros_like(w)
    b = np.zeros_like(w)

    m = (w >= 380) & (w < 440)
    r[m] = -(w[m] - 440) / 60.0
    b[m] = 1.0

    m = (w >= 440) & (w < 490)
    g[m] = (w[m] - 440) / 50.0
    b[m] = 1.0

    m = (w >= 490) & (w < 510)
    g[m] = 1.0
    b[m] = -(w[m] - 510) / 20.0

    m = (w >= 510) & (w < 580)
    r[m] = (w[m] - 510) / 70.0
    g[m] = 1.0

    m = (w >= 580) & (w < 645)
    r[m] = 1.0
    g[m] = -(w[m] - 645) / 65.0

    m = (w >= 645) & (w <= 780)
    r[m] = 1.0

    # Gentle intensity falloff at spectral extremes (380-420 and 700-780)
    factor = np.ones_like(w)
    m = (w >= 380) & (w < 420)
    factor[m] = 0.25 + 0.75 * (w[m] - 380) / 40.0
    m = (w > 700) & (w <= 780)
    factor[m] = 0.25 + 0.75 * (780 - w[m]) / 80.0

    rgb = np.stack([r, g, b], axis=-1) * factor[:, None]
    # Soften extreme neon saturation slightly to match editorial aesthetic
    rgb = np.clip(rgb, 0.0, 1.0) ** 0.85
    return rgb


def save_hero_moon(radius, rgb_opac, out_path: Path, cache: dict) -> None:
    """1. Borderless deep-space square hero render of the eclipsed Moon."""
    img = render_spherical_moon(
        radius,
        rgb_opac,
        moon_offset_m=2_860_000.0,
        exposure_stops=9.8,
        size=840,
        padding=1.16,
        bg_rgb=SPACE_RGB,
        albedo_cache=cache,
    )
    arr = np.rint(np.clip(img, 0.0, 1.0) * 255.0).astype(np.uint8)
    Image.fromarray(arr, mode="RGB").save(out_path, format="PNG", optimize=True, compress_level=9)


def save_geometry_schematic(radius, rgb_opac, out_path: Path, cache: dict) -> None:
    """2. Clean Chinese optical principle schematic (Sun -> Earth atmosphere -> Moon)."""
    with plt.rc_context(ZH_RC):
        fig, ax = plt.subplots(figsize=(12.2, 6.4), dpi=200)
        ax.set_xlim(0.0, 12.2)
        ax.set_ylim(0.0, 6.4)
        ax.set_aspect("equal")
        ax.axis("off")

        # Title block
        ax.text(
            0.35, 6.08,
            "太阳光如何穿过地球大气，在月面上染出红与蓝？",
            fontsize=17, fontweight="bold", color=INK, va="top",
        )
        ax.text(
            0.35, 5.66,
            "光学原理示意图（天体尺寸与大气厚度为便于阅读而夸张；上下两束光线对比低空与高空大气的滤光分工）",
            fontsize=9.8, color=MUTED, va="top",
        )

        # Coordinate landmarks
        cy = 2.85
        ex, er = 4.15, 0.78      # Earth center & solid radius
        r_trop = 0.94            # Troposphere shell outer radius (0-12 km)
        r_oz = 1.14              # Ozone shell outer radius (20-40 km)
        mx = 9.75                # Moon plane x

        # Penumbra & umbra cones (soft warm-cool neutral shading on paper)
        penumbra_poly = Polygon(
            [(ex, cy + r_oz), (11.75, cy + 2.18), (11.75, cy - 2.18), (ex, cy - r_oz)],
            closed=True, facecolor="#ece9e1", edgecolor="none", zorder=1,
        )
        umbra_poly = Polygon(
            [(ex, cy + er), (11.75, cy + 0.56), (11.75, cy - 0.56), (ex, cy - er)],
            closed=True, facecolor="#d6d2cb", edgecolor="none", zorder=2,
        )
        ax.add_patch(penumbra_poly)
        ax.add_patch(umbra_poly)

        # Geometric boundary dashed lines & shadow axis
        ax.plot([ex, 11.75], [cy + r_oz, cy + 2.18], color="#9c988f", lw=1.0, ls=":", zorder=3)
        ax.plot([ex, 11.75], [cy - r_oz, cy - 2.18], color="#9c988f", lw=1.0, ls=":", zorder=3)
        ax.plot([ex, 11.75], [cy + er, cy + 0.56], color="#7a7770", lw=1.1, ls="--", zorder=3)
        ax.plot([ex, 11.75], [cy - er, cy - 0.56], color="#7a7770", lw=1.1, ls="--", zorder=3)
        ax.plot([0.9, 11.75], [cy, cy], color="#9a958b", lw=0.9, ls="-.", zorder=3, alpha=0.8)

        # Shadow labels (placed in clean open regions away from ray paths)
        ax.text(7.35, cy + 1.24, "半影区（仍有部分直射阳光）", fontsize=9.1, color=MUTED, ha="center", zorder=4)
        ax.text(6.65, cy - 0.34, "本影区", fontsize=10.2, fontweight="bold", color="#464b54", ha="center", va="center", zorder=4)
        ax.text(6.65, cy - 0.56, "阳光被地球遮挡，仅靠大气折射光", fontsize=8.1, color="#565d67", ha="center", va="center", zorder=4)
        ax.text(11.68, cy - 0.14, "地影轴", fontsize=8.4, color=MUTED, ha="right", va="top", zorder=4)

        # Sun on the left (glowing layered circles)
        sx = 0.82
        for rad, alpha, col in [(0.92, 0.12, "#f5be4f"), (0.76, 0.24, "#f7c962"), (0.62, 1.0, "#f5b83d")]:
            ax.add_patch(Circle((sx, cy), rad, facecolor=col, edgecolor="none", alpha=alpha, zorder=4))
        ax.text(sx, cy, "太阳", fontsize=11.5, fontweight="bold", color="#5c3605", ha="center", va="center", zorder=5)
        ax.text(sx, cy - 1.12, "入射白光", fontsize=9.3, color="#8a5a12", ha="center", zorder=5)

        # Incoming white sunlight beams (gold-amber arrows)
        for y_ray in (cy + 1.04, cy + 0.86, cy - 0.86, cy - 1.04):
            ax.annotate(
                "", xy=(ex - 0.12, y_ray), xytext=(sx + 0.68, y_ray),
                arrowprops=dict(arrowstyle="-|>", color="#d89b2d", lw=1.6, alpha=0.85, mutation_scale=11),
                zorder=4,
            )

        # Earth + two atmospheric shells (drawn back-to-front)
        ax.add_patch(Circle((ex, cy), r_oz, facecolor="#78b7eb", edgecolor="#3f85c6", lw=1.0, alpha=0.42, zorder=5))
        ax.add_patch(Circle((ex, cy), r_trop, facecolor="#e89a54", edgecolor="#c46b27", lw=1.0, alpha=0.58, zorder=6))
        # Earth body (day side slightly lighter blue-slate, night side darker navy)
        ax.add_patch(Circle((ex, cy), er, facecolor="#264366", edgecolor="#192d46", lw=1.2, zorder=7))
        ax.add_patch(Wedge((ex, cy), er, 90, 270, facecolor="#3c6b9c", edgecolor="none", zorder=8))
        ax.text(ex, cy, "地球", fontsize=11.5, fontweight="bold", color="white", ha="center", va="center", zorder=9)

        # Real rendered mini eclipsed Moon positioned spanning umbra interior + upper umbra edge!
        # Rotate 90 deg CCW so the bright blue umbra-edge limb faces UP toward the upper umbra edge!
        moon_img = render_spherical_moon(
            radius, rgb_opac,
            moon_offset_m=2_860_000.0,
            exposure_stops=10.2,
            size=260,
            padding=1.04,
            bg_rgb=np.array([0.0, 0.0, 0.0]),
            albedo_cache=cache,
        )
        # Rotate 90° CCW so right edge (r=4600 km, blue) points UP toward upper umbra edge,
        # and left edge (r=1120 km, copper-red) sits deeper inside the umbra near the axis!
        moon_rot = np.rot90(moon_img, k=1)
        # Build crisp circular RGBA for seamless transparent placement on the shadow cone
        yy_m, xx_m = np.mgrid[:260, :260]
        r_m = np.hypot((xx_m + 0.5) / 260 * 2 - 1, (yy_m + 0.5) / 260 * 2 - 1)
        alpha_m = np.clip((1.0 / 1.04 - r_m) / (2.5 / 260) + 0.5, 0.0, 1.0)
        moon_rgba = np.dstack([moon_rot, alpha_m])
        moon_y = cy + 0.44
        ab = AnnotationBbox(OffsetImage(moon_rgba, zoom=0.33), (mx, moon_y), frameon=False, zorder=10)
        ax.add_artist(ab)

        # --- Ray Path 1 (UPPER): Grazing high ozone layer -> icy blue onto umbra edge ---
        ax.add_patch(FancyArrowPatch(
            (ex - 0.02, cy + 1.04), (mx - 0.58, moon_y + 0.50),
            connectionstyle="arc3,rad=-0.04",
            arrowstyle="-|>", mutation_scale=15,
            color=OZONE_BLUE, lw=2.6, zorder=9,
        ))

        # --- Ray Path 2 (LOWER): Passing low troposphere -> refracted strongly as copper-red into deep umbra ---
        ax.add_patch(FancyArrowPatch(
            (ex - 0.02, cy - 0.86), (mx - 0.62, moon_y - 0.22),
            connectionstyle="arc3,rad=-0.08",
            arrowstyle="-|>", mutation_scale=15,
            color=COPPER, lw=2.8, zorder=9,
        ))
        # Subtle upper low-troposphere red ray bending into the middle of the umbra
        ax.add_patch(FancyArrowPatch(
            (ex - 0.02, cy + 0.86), (mx - 0.64, moon_y + 0.05),
            connectionstyle="arc3,rad=0.07",
            arrowstyle="-|>", mutation_scale=13,
            color=COPPER, lw=2.0, alpha=0.75, ls="--", zorder=9,
        ))

        # Callout boxes for the two atmospheric shells & ray paths (generous clean spacing, ZERO overlap!)
        # Top-left box: Ozone layer
        box_kw_blue = dict(boxstyle="round,pad=0.45", facecolor="#eef5fc", edgecolor="#8eb8e0", lw=1.1)
        ax.annotate(
            "① 高空臭氧层（20–40 km）→ 绿松石带\n"
            "高空空气稀薄、折射较弱，光线掠过臭氧层时，\n"
            "500–700 nm 黄橙光被吸收，留下青蓝辉光落在本影边缘。",
            xy=(ex + 0.45, cy + 1.06), xytext=(1.95, 4.92),
            ha="left", va="center", fontsize=8.8, color="#173d66",
            bbox=box_kw_blue,
            arrowprops=dict(arrowstyle="-|>", color=OZONE_BLUE, lw=1.2, connectionstyle="arc3,rad=-0.12"),
            zorder=12,
        )

        # Bottom-left box: Troposphere & Aerosol
        box_kw_red = dict(boxstyle="round,pad=0.45", facecolor="#fcf2eb", edgecolor="#e0a37d", lw=1.1)
        ax.annotate(
            "② 低空对流层（0–12 km）→ 铜红本影光\n"
            "贴近地面的光线穿过最浓厚的大气与气溶胶，\n"
            "蓝绿短波被瑞利散射大幅削弱，仅剩红橙光大幅折射进本影深处。",
            xy=(ex + 0.35, cy - 0.88), xytext=(1.95, 0.72),
            ha="left", va="center", fontsize=8.8, color="#6d2911",
            bbox=box_kw_red,
            arrowprops=dict(arrowstyle="-|>", color=COPPER, lw=1.2, connectionstyle="arc3,rad=0.12"),
            zorder=12,
        )

        # Right callouts pointing to the real rendered Moon (with subtle paper pill so lines never cut text)
        pill_kw = dict(boxstyle="round,pad=0.25", facecolor=PAPER_BG, edgecolor="none", alpha=0.92)
        ax.annotate(
            "绿松石带\n（本影边界 ≈ 4600 km）",
            xy=(mx + 0.14, moon_y + 0.62), xytext=(10.25, 5.05),
            ha="center", va="center", fontsize=9.0, fontweight="bold", color=OZONE_BLUE,
            bbox=pill_kw,
            arrowprops=dict(arrowstyle="-|>", color=OZONE_BLUE, lw=1.2, connectionstyle="arc3,rad=-0.12"),
            zorder=12,
        )
        ax.annotate(
            "铜红暗部\n（本影深处）",
            xy=(mx + 0.22, moon_y - 0.42), xytext=(10.55, 1.25),
            ha="center", va="center", fontsize=9.0, fontweight="bold", color=COPPER,
            arrowprops=dict(arrowstyle="-|>", color=COPPER, lw=1.2, connectionstyle="arc3,rad=0.14"),
            zorder=12,
        )
        ax.text(
            mx - 0.25, cy - 0.92,
            "月球（由真实求解器渲染）",
            fontsize=8.8, color=INK, ha="center", va="top", zorder=12,
        )

        # Footer note
        ax.text(
            0.35, 0.10,
            "说明：真实地球半径 6,371 km，大气有效高度约 60 km（不足地球半径 1%），月球距地球约 384,400 km。",
            fontsize=8.2, color=MUTED, va="bottom",
        )

        fig.savefig(out_path, dpi=200, bbox_inches="tight", pad_inches=0.18, facecolor=PAPER_BG)
        plt.close(fig)


def save_ozone_compare(res_opac, rgb_on, rgb_off, out_path: Path, cache: dict) -> None:
    """3. Ozone 0 DU vs 300 DU side-by-side Moon + umbra-edge spectrum with rainbow bar."""
    radius = res_opac.radius_m
    wl = res_opac.wavelength_nm

    moon_off = render_spherical_moon(
        radius, rgb_off, moon_offset_m=2_860_000.0, exposure_stops=8.1,
        size=480, padding=1.14, bg_rgb=SPACE_RGB, albedo_cache=cache,
    )
    moon_on = render_spherical_moon(
        radius, rgb_on, moon_offset_m=2_860_000.0, exposure_stops=9.5,
        size=480, padding=1.14, bg_rgb=SPACE_RGB, albedo_cache=cache,
    )

    idx_edge = int(np.argmin(np.abs(radius - 4_460_000.0)))
    r_km = radius[idx_edge] / 1000.0
    t_on = res_opac.irradiance[idx_edge] / res_opac.reference_irradiance
    t_off = res_opac.irradiance_no_ozone[idx_edge] / res_opac.reference_irradiance

    with plt.rc_context(ZH_RC):
        fig = plt.figure(figsize=(11.2, 8.9), dpi=190)
        gs = fig.add_gridspec(
            3, 2,
            height_ratios=[4.3, 3.0, 0.32],
            hspace=0.44, wspace=0.08,
            left=0.08, right=0.96, top=0.855, bottom=0.095,
        )

        fig.suptitle(
            "为什么本影边缘有一抹绿松石带？——臭氧层的「去黄滤镜」",
            x=0.08, y=0.962, ha="left", fontsize=16.5, fontweight="bold", color=INK,
        )
        fig.text(
            0.08, 0.910,
            "相同大气密度、折射与气溶胶（OPAC 先验）；移除臭氧后通光量增大约 2.7 倍，左图相应降曝 1.4 EV 以在相近亮度下纯粹对比色相",
            fontsize=10.0, color=MUTED,
        )

        # Top row: two deep-space Moon panels
        ax_l = fig.add_subplot(gs[0, 0])
        ax_r = fig.add_subplot(gs[0, 1])
        for ax, img, title, sub, title_col in [
            (ax_l, moon_off, "关掉臭氧（0 DU · +8.1 EV）", "绿松石带消失，月面过渡为单一橙黄（降曝以保留月面纹理）", AMBER),
            (ax_r, moon_on, "典型臭氧（300 DU · +9.5 EV）", "右侧本影边缘浮现清透绿松石带", OZONE_BLUE),
        ]:
            ax.imshow(img, origin="upper")
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(True)
                sp.set_color("#252d3d")
                sp.set_linewidth(1.0)
            ax.set_title(title, loc="left", fontsize=12.5, fontweight="bold", color=title_col, pad=8)
            ax.text(
                0.5, -0.055, sub, transform=ax.transAxes,
                ha="center", va="top", fontsize=9.3, color=MUTED,
            )

        # Clean callout arrow in the upper-right dark space pointing to the icy-blue limb
        ax_r.annotate(
            "绿松石带",
            xy=(436, 200), xytext=(390, 44),
            color="#c8e5ff", fontsize=9.6, fontweight="bold", ha="center",
            arrowprops=dict(arrowstyle="-|>", color="#8cc8ff", lw=1.4, connectionstyle="arc3,rad=-0.18"),
        )

        # Middle row: linear transmission spectrum at r = 4460 km
        ax_spec = fig.add_subplot(gs[1, :])
        ax_spec.axvspan(500, 700, color="#d7e6f7", alpha=0.55, zorder=1)
        ax_spec.plot(wl, t_off * 1e3, color=AMBER, lw=2.2, ls="--", label="无臭氧（0 DU）", zorder=3)
        ax_spec.plot(wl, t_on * 1e3, color=OZONE_BLUE, lw=2.6, label="典型臭氧（300 DU）", zorder=4)
        ax_spec.fill_between(
            wl, t_on * 1e3, t_off * 1e3,
            where=(wl >= 490) & (wl <= 720),
            color=OZONE_BLUE, alpha=0.14, zorder=2,
        )

        ax_spec.set_xlim(380, 780)
        ymax = max(t_off.max(), t_on.max()) * 1e3 * 1.14
        ax_spec.set_ylim(0, ymax)
        ax_spec.set_ylabel(r"光谱透射率 $E / F\ (\times 10^{-3})$", fontsize=10.2)
        ax_spec.set_title(
            f"本影边缘（距影轴 {r_km:,.0f} km）处的光谱透射率对比",
            loc="left", fontsize=12.0, fontweight="bold", pad=10,
        )
        ax_spec.grid(axis="y", color=RULE, lw=0.7)
        ax_spec.legend(frameon=False, loc="upper left", fontsize=10.0)
        ax_spec.tick_params(labelbottom=False)

        # Clean annotations directly explaining the spectrum
        ax_spec.text(
            600, ymax * 0.92,
            "臭氧 Chappuis 吸收带（500–700 nm）",
            ha="center", va="top", fontsize=9.4, fontweight="bold", color="#1b4d82",
        )
        idx600 = int(np.argmin(np.abs(wl - 600)))
        ax_spec.annotate(
            "600 nm 黄橙光被削弱近 80%",
            xy=(600, t_on[idx600] * 1e3), xytext=(600, t_on[idx600] * 1e3 + ymax * 0.30),
            ha="center", va="bottom", fontsize=9.1, color="#1b4d82",
            arrowprops=dict(arrowstyle="-|>", color=OZONE_BLUE, lw=1.2),
        )
        idx475 = int(np.argmin(np.abs(wl - 475)))
        ax_spec.annotate(
            "蓝青波段几乎未被吸收\n相对黄橙光凸显出来",
            xy=(475, t_on[idx475] * 1e3), xytext=(418, ymax * 0.57),
            ha="center", va="center", fontsize=8.8, color=INK,
            arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.1),
        )

        # Bottom thin row: visible rainbow color bar aligned 1:1 with wavelength axis
        ax_bar = fig.add_subplot(gs[2, :], sharex=ax_spec)
        wl_fine = np.linspace(380, 780, 800)
        rainbow = wavelength_to_srgb(wl_fine)[None, :, :]
        ax_bar.imshow(rainbow, extent=[380, 780, 0, 1], aspect="auto")
        ax_bar.set_yticks([])
        ax_bar.set_xlabel("波长（nm）——下方色带对应各波长的肉眼可见颜色", fontsize=10.0, labelpad=6)
        for sp in ax_bar.spines.values():
            sp.set_visible(True)
            sp.set_color("#b9b4a8")
            sp.set_linewidth(0.8)

        # Tighten spacing between spectrum and rainbow strip
        pos_s = ax_spec.get_position()
        pos_b = ax_bar.get_position()
        ax_bar.set_position([pos_s.x0, pos_s.y0 - 0.042, pos_s.width, 0.028])

        fig.savefig(out_path, dpi=190, facecolor=PAPER_BG)
        plt.close(fig)


def save_aerosol_compare(res_mol, res_opac, res_high, rgb_mol, rgb_opac, rgb_high, out_path: Path, cache: dict) -> None:
    """4. 3-up horizontal aerosol Moon strip (locked +10 EV) + radial relative brightness."""
    radius = res_opac.radius_m
    wl = res_opac.wavelength_nm
    ev = 10.0
    offset_m = 2_860_000.0

    y_mol = relative_photopic(res_mol.irradiance, wl, res_mol.reference_irradiance)
    y_opac = relative_photopic(res_opac.irradiance, wl, res_opac.reference_irradiance)
    y_high = relative_photopic(res_high.irradiance, wl, res_high.reference_irradiance)

    i_ctr = int(np.argmin(np.abs(radius - offset_m)))

    moons = [
        (
            render_spherical_moon(radius, rgb_mol, moon_offset_m=offset_m, exposure_stops=ev, size=420, padding=1.14, albedo_cache=cache),
            "① 纯分子大气",
            f"无气溶胶 · 月心 ≈ 满月的 1 / {round(1 / y_mol[i_ctr]):,}",
            MOL_TEAL,
        ),
        (
            render_spherical_moon(radius, rgb_opac, moon_offset_m=offset_m, exposure_stops=ev, size=420, padding=1.14, albedo_cache=cache),
            "② 常规背景气溶胶（OPAC）",
            f"AOD=0.013, RH=50% · 月心 ≈ 1 / {round(1 / y_opac[i_ctr]):,}",
            COPPER,
        ),
        (
            render_spherical_moon(radius, rgb_high, moon_offset_m=offset_m, exposure_stops=ev, size=420, padding=1.14, albedo_cache=cache),
            "③ 高气溶胶 / 火山灰情景",
            f"AOD=0.08, RH=80% · 月心 ≈ 1 / {round(1 / y_high[i_ctr]):,}",
            DEEP_CRIMSON,
        ),
    ]

    with plt.rc_context(ZH_RC):
        fig = plt.figure(figsize=(11.4, 8.2), dpi=190)
        gs = fig.add_gridspec(
            2, 3,
            height_ratios=[3.9, 3.2],
            hspace=0.36, wspace=0.09,
            left=0.08, right=0.96, top=0.865, bottom=0.10,
        )

        fig.suptitle(
            "气溶胶怎样让月食变暗、变深红？",
            x=0.08, y=0.962, ha="left", fontsize=16.5, fontweight="bold", color=INK,
        )
        fig.text(
            0.08, 0.910,
            "三幅月面共享完全相同的曝光（+10 EV）、太阳白点与 300 DU 臭氧，仅增加大气中的悬浮气溶胶含量",
            fontsize=10.0, color=MUTED,
        )

        for col, (img, title, caption, color) in enumerate(moons):
            ax = fig.add_subplot(gs[0, col])
            ax.imshow(img, origin="upper")
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(True)
                sp.set_color("#252d3d")
                sp.set_linewidth(1.0)
            ax.set_title(title, loc="left", fontsize=11.3, fontweight="bold", color=color, pad=7)
            ax.text(
                0.5, -0.06, caption, transform=ax.transAxes,
                ha="center", va="top", fontsize=8.8, color=MUTED,
            )

        # Bottom curve: relative brightness ratio (Y / Y_molecular) from 0 to 5500 km
        ax_b = fig.add_subplot(gs[1, :])
        mask_r = radius <= 5_500_000.0
        r_km = radius[mask_r] / 1000.0
        ratio_opac = (y_opac[mask_r] / y_mol[mask_r]) * 100.0
        ratio_high = (y_high[mask_r] / y_mol[mask_r]) * 100.0

        umbra_km = (Geometry().magnification * EARTH_RADIUS_M - Geometry().solar_blur_m) / 1000.0
        ax_b.axvspan(0, umbra_km, color="#f4eee7", alpha=0.55, zorder=0)
        ax_b.axhline(100.0, color=MOL_TEAL, lw=1.4, ls=":", label="① 纯分子大气基准（100%）", zorder=2)
        ax_b.plot(r_km, ratio_opac, color=COPPER, lw=2.5, label="② 常规背景气溶胶（OPAC，AOD=0.013, RH=50%）", zorder=3)
        ax_b.plot(r_km, ratio_high, color=DEEP_CRIMSON, lw=2.6, ls="--", label="③ 高气溶胶 / 火山灰情景（AOD=0.08, RH=80%）", zorder=4)
        ax_b.axvline(umbra_km, color="#6d7580", lw=1.2, ls="--", zorder=2)

        ax_b.set_xlim(0, 5500)
        ax_b.set_ylim(-3, 114)
        ax_b.set_yticks([0, 20, 40, 60, 80, 100])
        ax_b.set_yticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
        ax_b.set_xlabel("距地影轴距离（km）", fontsize=10.2)
        ax_b.set_ylabel("相对纯分子大气的亮度比", fontsize=10.2)
        ax_b.set_title(
            "不同地影半径处的亮度衰减：本影越深，气溶胶消光越剧烈",
            loc="left", fontsize=12.0, fontweight="bold", pad=26,
        )
        ax_b.grid(axis="y", color=RULE, lw=0.7)
        ax_b.legend(
            frameon=False, loc="upper left", bbox_to_anchor=(-0.01, 1.125),
            ncol=3, fontsize=8.8, columnspacing=1.2, handlelength=2.0,
        )

        # Clear explanatory annotations in wide-open spaces (zero collisions!)
        ax_b.text(umbra_km + 95, 16, f"本影边缘\n≈ {umbra_km:,.0f} km", fontsize=8.9, color="#49515c", va="bottom")
        ax_b.annotate(
            "本影深处光线贴地穿行最长，\n高气溶胶几乎把光完全挡住",
            xy=(1350, 2.0), xytext=(520, 19),
            fontsize=8.8, color=DEEP_CRIMSON,
            arrowprops=dict(arrowstyle="-|>", color=DEEP_CRIMSON, lw=1.2),
        )
        ax_b.annotate(
            "进入半影后直射阳光占主导，\n气溶胶影响迅速消失",
            xy=(4960, 99.0), xytext=(3300, 80),
            fontsize=8.8, color=MUTED, ha="center",
            arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.1, connectionstyle="arc3,rad=-0.10"),
        )

        fig.savefig(out_path, dpi=190, facecolor=PAPER_BG)
        plt.close(fig)


def save_shadow_profile_zh(res_opac, rgb_on, rgb_off, out_path: Path) -> None:
    """5. Upgraded Chinese shadow profile with clear markers and bordered color strips."""
    radius = res_opac.radius_m
    wl = res_opac.wavelength_nm
    r_km = radius / 1000.0
    ev = 10.0

    y_on = relative_photopic(res_opac.irradiance, wl, res_opac.reference_irradiance)
    y_off = relative_photopic(res_opac.irradiance_no_ozone, wl, res_opac.reference_irradiance)
    diag_lin = linear_display_rgb(
        res_opac.irradiance, wl, res_opac.reference_irradiance, normalize_luminance=True,
    )

    g = Geometry()
    umbra_km = (g.magnification * EARTH_RADIUS_M - g.solar_blur_m) / 1000.0
    penumbra_km = (g.magnification * EARTH_RADIUS_M + g.solar_blur_m) / 1000.0
    moon_lo_km = (2_860_000.0 - MOON_RADIUS_M) / 1000.0
    moon_hi_km = (2_860_000.0 + MOON_RADIUS_M) / 1000.0

    strip_r = np.linspace(radius[0], radius[-1], 1400)

    def make_strip(linear, exposure=0.0):
        interp = np.stack([np.interp(strip_r, radius, linear[:, c]) for c in range(3)], axis=-1)
        return finish_display(interp, exposure)

    strips = [
        (make_strip(rgb_on, ev), f"含臭氧（+{ev:g} EV 实景曝光）"),
        (make_strip(rgb_off, ev), f"无臭氧（+{ev:g} EV 实景曝光）"),
        (make_strip(diag_lin, 0.0), "含臭氧（等亮度色度诊断*）"),
    ]

    with plt.rc_context(ZH_RC):
        fig, axes = plt.subplots(
            4, 1, figsize=(11.2, 7.8), dpi=190, sharex=True,
            gridspec_kw={"height_ratios": [4.6, 0.56, 0.56, 0.56], "hspace": 0.34},
        )
        fig.subplots_adjust(left=0.20, right=0.96, top=0.875, bottom=0.11)

        fig.suptitle(
            "横穿地球影子：从本影中心到半影边缘的亮度与颜色",
            x=0.05, y=0.962, ha="left", fontsize=16.0, fontweight="bold", color=INK,
        )
        fig.text(
            0.05, 0.912,
            "常规背景气溶胶（OPAC 先验，RH=50%）在月球轨道面上的径向照度分布与真实色带",
            fontsize=9.8, color=MUTED,
        )

        ax = axes[0]
        # Shaded Moon disk span for default x_km = 2860 km
        ax.axvspan(moon_lo_km, moon_hi_km, color="#f2e7dc", alpha=0.65, zorder=0)
        ax.semilogy(r_km, np.maximum(y_on, 1e-12), color=COPPER, lw=2.4, label="典型臭氧（300 DU）", zorder=3)
        ax.semilogy(r_km, np.maximum(y_off, 1e-12), color=MOL_TEAL, lw=1.9, ls="--", label="无臭氧（0 DU）", zorder=3)
        ax.axhline(1.0, color="#9fa6ae", lw=0.9, zorder=1)
        ax.axvline(umbra_km, color="#5d6775", lw=1.2, ls="--", zorder=2)
        ax.axvline(penumbra_km, color="#8f97a2", lw=1.0, ls=":", zorder=2)

        ax.set_xlim(0, 9000)
        ax.set_ylim(1.5e-5, 2.2)
        ax.set_ylabel(r"相对满月照度（$E_v / F_v$）", fontsize=10.2)
        ax.grid(axis="y", color=RULE, lw=0.7)
        ax.legend(frameon=False, loc="center right", bbox_to_anchor=(0.98, 0.36), fontsize=9.8)

        # Intuitive labels right on the plot
        ax.text(
            (moon_lo_km + moon_hi_km) / 2, 0.35,
            "默认月盘覆盖区间\n（月心 2860 km）",
            ha="center", va="center", fontsize=8.8, color="#8c4b27",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#fbf6f0", edgecolor="#e2c8b0", lw=0.8),
        )
        ax.text(umbra_km + 90, 2.5e-5, f"本影边缘 ≈ {umbra_km:,.0f} km", fontsize=8.8, color="#49525e", va="bottom")
        ax.text(penumbra_km - 100, 2.5e-5, f"半影边缘 ≈ {penumbra_km:,.0f} km", fontsize=8.5, color=MUTED, ha="right", va="bottom")
        ax.text(220, 1.15, "满月直射基准 = 1", fontsize=8.4, color=MUTED, va="bottom")

        extent = [0, 9000, 0, 1]
        for ax_s, (strip, label) in zip(axes[1:], strips, strict=True):
            ax_s.imshow(strip[None, :, :], extent=extent, aspect="auto", origin="lower")
            ax_s.axvline(umbra_km, color="#303846", lw=1.0, ls="--", alpha=0.55)
            ax_s.set_yticks([])
            ax_s.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=9.2, color=INK, labelpad=10)
            # Subtle dark border on ALL four sides so bright penumbra doesn't disappear into paper!
            for sp in ax_s.spines.values():
                sp.set_visible(True)
                sp.set_color("#9f9b90")
                sp.set_linewidth(0.9)

        axes[-1].set_xlabel("距地影轴距离（km）", fontsize=10.2, labelpad=6)
        fig.text(
            0.05, 0.025,
            "*等亮度色度诊断将各半径亮度拉齐，只展示纯色相变化（可见 4300–4750 km 的绿松石带），不代表真实明暗。",
            fontsize=8.5, color=MUTED,
        )

        fig.savefig(out_path, dpi=190, facecolor=PAPER_BG)
        plt.close(fig)


def generate_all(out_dir: Path) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    if not ALBEDO_PATH.exists():
        raise FileNotFoundError(f"Missing Moon albedo texture: {ALBEDO_PATH}")

    radius = np.arange(0, 9_000_001, 20_000, dtype=float)
    wl = np.arange(380, 781, 5, dtype=float)

    print("Running eclipse solver for 3 atmospheric scenarios...")
    res_opac = simulate(radius, wl, atmosphere=Atmosphere(ozone_du=300.0), aerosol_profile=AerosolColumn.opac_default())
    res_mol = simulate(radius, wl, atmosphere=Atmosphere(ozone_du=300.0), aerosol_profile=None)
    res_high = simulate(
        radius, wl,
        atmosphere=Atmosphere(ozone_du=300.0),
        aerosol_profile=AerosolColumn.opac_default(ft_aod550=0.08, rh=0.80),
    )

    rgb_opac = linear_display_rgb(res_opac.irradiance, wl, res_opac.reference_irradiance)
    rgb_opac_no_o3 = linear_display_rgb(res_opac.irradiance_no_ozone, wl, res_opac.reference_irradiance)
    rgb_mol = linear_display_rgb(res_mol.irradiance, wl, res_mol.reference_irradiance)
    rgb_high = linear_display_rgb(res_high.irradiance, wl, res_high.reference_irradiance)

    cache: dict = {}
    outputs = [
        out_dir / "umbrelume-hero-moon.png",
        out_dir / "umbrelume-geometry-zh.png",
        out_dir / "umbrelume-ozone-compare-zh.png",
        out_dir / "umbrelume-aerosol-compare-zh.png",
        out_dir / "umbrelume-shadow-profile-zh.png",
    ]

    print("Rendering 1/5: umbrelume-hero-moon.png")
    save_hero_moon(radius, rgb_opac, outputs[0], cache)

    print("Rendering 2/5: umbrelume-geometry-zh.png")
    save_geometry_schematic(radius, rgb_opac, outputs[1], cache)

    print("Rendering 3/5: umbrelume-ozone-compare-zh.png")
    save_ozone_compare(res_opac, rgb_opac, rgb_opac_no_o3, outputs[2], cache)

    print("Rendering 4/5: umbrelume-aerosol-compare-zh.png")
    save_aerosol_compare(res_mol, res_opac, res_high, rgb_mol, rgb_opac, rgb_high, outputs[3], cache)

    print("Rendering 5/5: umbrelume-shadow-profile-zh.png")
    save_shadow_profile_zh(res_opac, rgb_opac, rgb_opac_no_o3, outputs[4])

    for p in outputs:
        print(f"  wrote {p} ({p.stat().st_size / 1024:.1f} KiB)")
    return outputs


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    generate_all(args.out)


if __name__ == "__main__":
    main()
