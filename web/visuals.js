// Visual presentation helpers for Umbrelume Web Demo:
// - Spherical NASA LRO lunar albedo + Lommel-Seeliger/roughness limb profile
// - Live color-rendered Earth-shadow navigator canvas
// - Live moon-center transmission spectrum chart (with rainbow strip + ozone band)
// - Live radial shadow profile chart (with color strip + Moon disk span bracket)
import {sample} from './kernel.js';

const SRGB_TO_LIN = new Float32Array(256);
for (let i = 0; i < 256; i++) {
  const u = i / 255;
  SRGB_TO_LIN[i] = u <= 0.04045 ? u / 12.92 : ((u + 0.055) / 1.055) ** 2.4;
}

function encodeSrgb255(v) {
  return 255 * (v <= 0.0031308 ? 12.92 * v : 1.055 * v ** (1 / 2.4) - 0.055);
}

/**
 * Load web/moon_albedo.png and precompute a combined per-pixel surface factor:
 *   surface[p] = (albedo_linear[p] / disk_mean_albedo) * (0.84 + 0.16 * mu**0.55)
 * where mu = sqrt(1 - r_disk^2) is the cosine of the viewing/incidence angle.
 * Disk-average albedo equals 1.0 so no artificial hue or brightness bias is added.
 */
export async function loadLunarSurface(url = './moon_albedo.png', size = 560) {
  const img = await new Promise((resolve, reject) => {
    const el = new Image();
    el.decoding = 'async';
    el.onload = () => resolve(el);
    el.onerror = () => reject(new Error(`Failed to load lunar albedo texture: ${url}`));
    el.src = url;
  });
  const off = document.createElement('canvas');
  off.width = size;
  off.height = size;
  const octx = off.getContext('2d', {willReadFrequently: true});
  octx.drawImage(img, 0, 0, size, size);
  const raw = octx.getImageData(0, 0, size, size).data;

  const lin = new Float32Array(size * size);
  const limb = new Float32Array(size * size);
  let sum = 0;
  let count = 0;

  for (let py = 0; py < size; py++) {
    const dy = ((py + 0.5) / size) * 2 - 1;
    for (let px = 0; px < size; px++) {
      const dx = ((px + 0.5) / size) * 2 - 1;
      const r2 = dx * dx + dy * dy;
      const p = py * size + px;
      if (r2 > 1) continue;
      const v = SRGB_TO_LIN[raw[p * 4]];
      lin[p] = v;
      sum += v;
      count++;
      const mu = Math.sqrt(Math.max(0, 1 - r2));
      // Physical full-moon regolith profile: Lommel-Seeliger (flat) + ~16% macroscopic roughness.
      limb[p] = 0.84 + 0.16 * mu ** 0.55;
    }
  }
  const mean = count > 0 && sum > 0 ? sum / count : 1;
  const factor = new Float32Array(size * size);
  for (let p = 0; p < factor.length; p++) {
    if (limb[p] > 0) factor[p] = (lin[p] / mean) * limb[p];
  }
  return {size, factor, mean};
}

/**
 * Draw the eclipsed Moon with spherical lunar albedo + regolith limb shading.
 * Uses a strictly monotonic hue-preserving soft highlight shoulder above 0.60
 * so bright lunar maria & highland texture is never mathematically cancelled out
 * by a hard max-channel clamp (e.g. when ozone is turned off at locked EV),
 * while preserving exact R:G:B chromaticity and linear response below 0.60.
 */
export function drawLunarMoon(ctx, rgb, map, ev, surface) {
  const size = map.size;
  const image = map.image ?? ctx.createImageData(size, size);
  map.image = image;
  const bytes = image.data;
  const factor = surface.factor;
  const gain = 2 ** ev;

  for (let p = 0; p < map.index.length; p++) {
    const idx = map.index[p];
    const offset = p * 4;
    if (idx < 0) {
      bytes[offset] = 0;
      bytes[offset + 1] = 0;
      bytes[offset + 2] = 0;
      bytes[offset + 3] = 0;
      continue;
    }
    const i = idx * 3;
    const w = map.weight[p];
    const u = 1 - w;
    const mod = factor[p] * gain;
    const red = Math.max(0, rgb[i] * u + rgb[i + 3] * w) * mod;
    const green = Math.max(0, rgb[i + 1] * u + rgb[i + 4] * w) * mod;
    const blue = Math.max(0, rgb[i + 2] * u + rgb[i + 5] * w) * mod;
    const peak = Math.max(red, green, blue);
    let k = 1;
    if (peak > 0.6) {
      const t = (peak - 0.6) / 1.4;
      k = (0.6 + (0.4 * t) / (1 + t)) / peak;
    }
    bytes[offset] = encodeSrgb255(red * k);
    bytes[offset + 1] = encodeSrgb255(green * k);
    bytes[offset + 2] = encodeSrgb255(blue * k);
    bytes[offset + 3] = 255;
  }
  ctx.putImageData(image, 0, 0);
  return image;
}

/**
 * Live radial Earth-shadow color field renderer aligned 1:1 with the SVG navigator
 * viewBox (-9500..+9500 km). Precomputes pixel->radius interpolation weights once.
 */
export function createShadowRenderer(canvas, radius) {
  const size = canvas.width;
  const ctx = canvas.getContext('2d');
  const index = new Int32Array(size * size);
  const weight = new Float32Array(size * size);
  const halfExtentM = 9_500_000;
  const maxR = radius[radius.length - 1];
  index.fill(-1);

  for (let py = 0; py < size; py++) {
    const y = (((py + 0.5) / size) * 2 - 1) * halfExtentM;
    for (let px = 0; px < size; px++) {
      const x = (((px + 0.5) / size) * 2 - 1) * halfExtentM;
      const r = Math.hypot(x, y);
      const p = py * size + px;
      if (r > maxR) continue;
      let lo = 0;
      let hi = radius.length - 1;
      while (hi - lo > 1) {
        const mid = (lo + hi) >> 1;
        if (radius[mid] <= r) lo = mid;
        else hi = mid;
      }
      index[p] = lo;
      weight[p] = (r - radius[lo]) / (radius[lo + 1] - radius[lo]);
    }
  }

  const image = ctx.createImageData(size, size);
  let lastRgb = null;
  let lastEv = NaN;

  return function renderShadow(rgb, ev) {
    if (rgb === lastRgb && ev === lastEv) return;
    lastRgb = rgb;
    lastEv = ev;
    const bytes = image.data;
    const gain = 2 ** ev;
    for (let p = 0; p < index.length; p++) {
      const idx = index[p];
      const off = p * 4;
      if (idx < 0) {
        bytes[off] = 6;
        bytes[off + 1] = 9;
        bytes[off + 2] = 21;
        bytes[off + 3] = 255;
        continue;
      }
      const i = idx * 3;
      const w = weight[p];
      const u = 1 - w;
      const rM = radius[idx] * u + radius[idx + 1] * w;
      let red = Math.max(0, rgb[i] * u + rgb[i + 3] * w) * gain;
      let green = Math.max(0, rgb[i + 1] * u + rgb[i + 4] * w) * gain;
      let blue = Math.max(0, rgb[i + 2] * u + rgb[i + 5] * w) * gain;
      const mx = Math.max(red, green, blue);
      if (mx > 1) {
        // Softly tone-map intense penumbra glare in the overview map so the
        // copper umbra, icy-blue rim, dashed guides, and Moon marker stay crisp.
        const compressed = 0.62 + 0.24 * Math.min(1, Math.log1p(mx - 1) / 6);
        const factor = compressed / mx;
        red *= factor;
        green *= factor;
        blue *= factor;
      }
      // Smoothly feather outer boundary beyond penumbra (~8200..9000 km) into deep space.
      const fade = rM <= 8_150_000 ? 1 : Math.max(0, 1 - (rM - 8_150_000) / 850_000);
      const sR = encodeSrgb255(red);
      const sG = encodeSrgb255(green);
      const sB = encodeSrgb255(blue);
      bytes[off] = sR * fade + 6 * (1 - fade);
      bytes[off + 1] = sG * fade + 9 * (1 - fade);
      bytes[off + 2] = sB * fade + 21 * (1 - fade);
      bytes[off + 3] = 255;
    }
    ctx.putImageData(image, 0, 0);
  };
}

/** Approximate visible-spectrum RGB for a wavelength in [380, 780] nm. */
function wavelengthColor(w) {
  let r = 0, g = 0, b = 0;
  if (w >= 380 && w < 440) { r = -(w - 440) / 60; b = 1; }
  else if (w < 490) { g = (w - 440) / 50; b = 1; }
  else if (w < 510) { g = 1; b = -(w - 510) / 20; }
  else if (w < 580) { r = (w - 510) / 70; g = 1; }
  else if (w < 645) { r = 1; g = -(w - 645) / 65; }
  else if (w <= 780) { r = 1; }

  let f = 1;
  if (w < 420) f = 0.28 + 0.72 * (w - 380) / 40;
  else if (w > 700) f = 0.28 + 0.72 * (780 - w) / 80;

  const to255 = c => Math.round(Math.max(0, Math.min(1, c * f)) ** 0.85 * 255);
  return `rgb(${to255(r)},${to255(g)},${to255(b)})`;
}

function setupHiDPI(canvas) {
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const rect = canvas.getBoundingClientRect();
  const cssW = Math.max(240, Math.round(rect.width || canvas.clientWidth || 360));
  const cssH = Math.max(150, Math.round(rect.height || canvas.clientHeight || 200));
  const targetW = Math.round(cssW * dpr);
  const targetH = Math.round(cssH * dpr);
  if (canvas.width !== targetW || canvas.height !== targetH) {
    canvas.width = targetW;
    canvas.height = targetH;
  }
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return {ctx, w: cssW, h: cssH};
}

/** Human-friendly full-moon brightness readout in Chinese. */
export function formatFullMoonRatio(y) {
  if (!Number.isFinite(y) || y <= 0) return '极暗（< 1 / 10¹²）';
  if (y >= 0.995) return '接近满月直射（≈ 100%）';
  if (y >= 0.05) return `约为满月的 ${(y * 100).toFixed(1)}%`;
  const inv = 1 / y;
  if (inv < 1000) return `约为满月的 1 / ${Math.round(inv)}`;
  if (inv < 1e6) return `约为满月的 1 / ${Math.round(inv).toLocaleString('en-US')}`;
  const exp = Math.floor(Math.log10(inv));
  const mant = inv / 10 ** exp;
  return `约为满月的 1 / (${mant.toFixed(1)}×10^${exp})`;
}

/**
 * Live moon-center transmission spectrum chart (380-780 nm):
 * linear scale normalized to the local maximum so the spectral shape & Chappuis
 * ozone dip are immediately legible at any shadow radius, paired with a rainbow bar.
 */
export function renderSpectrumChart(canvas, common, field, state) {
  const {ctx, w, h} = setupHiDPI(canvas);
  const pad = {top: 20, right: 16, bottom: 38, left: 48};
  const plotW = w - pad.left - pad.right;
  const plotH = h - pad.top - pad.bottom - 10; // reserve 10px for rainbow strip
  const r = Math.hypot(state.x_m, state.y_m);
  const wave = common.wave;
  const trans = sample(field.transmission, common.radius, r, wave.length);

  ctx.clearRect(0, 0, w, h);

  // Subtle plot background
  ctx.fillStyle = 'rgba(8, 13, 27, 0.55)';
  ctx.fillRect(pad.left, pad.top, plotW, plotH);

  const xOf = nm => pad.left + ((nm - 380) / 400) * plotW;

  // Shaded 500-700 nm ozone Chappuis absorption band
  const ozX0 = xOf(500);
  const ozX1 = xOf(700);
  ctx.fillStyle = state.du > 0 ? 'rgba(72, 152, 232, 0.14)' : 'rgba(130, 148, 175, 0.07)';
  ctx.fillRect(ozX0, pad.top, ozX1 - ozX0, plotH);

  ctx.fillStyle = state.du > 0 ? '#7fb8f2' : '#7a8a9e';
  ctx.font = '10.5px "PingFang SC", "Avenir Next", sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText(
    state.du > 0 ? '臭氧吸收带 (500–700 nm)' : '臭氧吸收带（当前 0 DU）',
    (ozX0 + ozX1) / 2,
    pad.top + 13
  );

  // Compute clean y ceiling
  let vmax = 0;
  for (let i = 0; i < trans.length; i++) if (trans[i] > vmax) vmax = trans[i];
  const yTop = vmax > 0 ? vmax * 1.16 : 1;

  // Horizontal grid lines
  ctx.strokeStyle = 'rgba(140, 157, 185, 0.16)';
  ctx.lineWidth = 1;
  ctx.font = '10px "Avenir Next", "Segoe UI", sans-serif';
  ctx.fillStyle = '#8d9fb8';
  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';
  for (let step = 0; step <= 3; step++) {
    const frac = step / 3;
    const y = pad.top + plotH * (1 - frac);
    ctx.beginPath();
    ctx.moveTo(pad.left, y);
    ctx.lineTo(pad.left + plotW, y);
    ctx.stroke();
    const val = yTop * frac;
    const label = val === 0 ? '0' : val >= 0.05 ? val.toFixed(2) : val.toExponential(1);
    ctx.fillText(label, pad.left - 6, y);
  }

  // Spectrum area fill using horizontal rainbow gradient!
  const grad = ctx.createLinearGradient(pad.left, 0, pad.left + plotW, 0);
  for (let nm = 380; nm <= 780; nm += 20) {
    grad.addColorStop((nm - 380) / 400, wavelengthColor(nm));
  }

  ctx.save();
  ctx.beginPath();
  for (let i = 0; i < wave.length; i++) {
    const x = xOf(wave[i]);
    const y = pad.top + plotH * (1 - Math.min(1, trans[i] / yTop));
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  }
  ctx.lineTo(xOf(wave[wave.length - 1]), pad.top + plotH);
  ctx.lineTo(xOf(wave[0]), pad.top + plotH);
  ctx.closePath();
  ctx.globalAlpha = 0.22;
  ctx.fillStyle = grad;
  ctx.fill();
  ctx.restore();

  // Crisp spectrum curve
  ctx.beginPath();
  for (let i = 0; i < wave.length; i++) {
    const x = xOf(wave[i]);
    const y = pad.top + plotH * (1 - Math.min(1, trans[i] / yTop));
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  }
  ctx.strokeStyle = '#edf3fb';
  ctx.lineWidth = 2;
  ctx.stroke();

  // Visible rainbow color bar directly beneath the x-axis
  const barY = pad.top + plotH + 4;
  const barH = 9;
  ctx.fillStyle = grad;
  ctx.fillRect(pad.left, barY, plotW, barH);
  ctx.strokeStyle = 'rgba(180, 198, 224, 0.35)';
  ctx.lineWidth = 1;
  ctx.strokeRect(pad.left + 0.5, barY + 0.5, plotW - 1, barH - 1);

  // Wavelength tick labels
  ctx.fillStyle = '#9db0c8';
  ctx.font = '10px "Avenir Next", "Segoe UI", sans-serif';
  ctx.textBaseline = 'top';
  for (const nm of [400, 500, 600, 700, 780]) {
    ctx.textAlign = nm === 780 ? 'right' : 'center';
    ctx.fillText(nm === 780 ? '780 nm' : String(nm), xOf(nm), barY + barH + 5);
  }

  // Axis unit caption top-left
  ctx.fillStyle = '#8d9fb8';
  ctx.font = '10px "PingFang SC", sans-serif';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'bottom';
  ctx.fillText('透射率 E / F', pad.left, pad.top - 5);
}

let profileStripCache = {rgb: null, ev: NaN, canvas: null};

function getProfileStrip(rgb, radius, ev) {
  if (profileStripCache.rgb === rgb && profileStripCache.ev === ev && profileStripCache.canvas) {
    return profileStripCache.canvas;
  }
  const n = 280;
  const c = profileStripCache.canvas ?? document.createElement('canvas');
  c.width = n;
  c.height = 1;
  const sctx = c.getContext('2d');
  const img = sctx.createImageData(n, 1);
  const bytes = img.data;
  const maxR = radius[radius.length - 1];
  const gain = 2 ** ev;
  for (let s = 0; s < n; s++) {
    const rM = ((s + 0.5) / n) * maxR;
    const col = sample(rgb, radius, rM, 3);
    const red = Math.max(0, col[0]) * gain;
    const green = Math.max(0, col[1]) * gain;
    const blue = Math.max(0, col[2]) * gain;
    const scale = Math.max(1, red, green, blue);
    const off = s * 4;
    bytes[off] = encodeSrgb255(red / scale);
    bytes[off + 1] = encodeSrgb255(green / scale);
    bytes[off + 2] = encodeSrgb255(blue / scale);
    bytes[off + 3] = 255;
  }
  sctx.putImageData(img, 0, 0);
  profileStripCache = {rgb, ev, canvas: c};
  return c;
}

/**
 * Live radial shadow profile chart (0-9000 km):
 * - Top log brightness curve (relativeY) with dashed umbra boundary
 * - Shaded vertical bracket showing exact Moon disk span [r_min, r_max]
 * - Bottom live horizontal color strip rendered at current EV
 */
export function renderProfileChart(canvas, common, field, manifest, state) {
  const {ctx, w, h} = setupHiDPI(canvas);
  const pad = {top: 20, right: 16, bottom: 38, left: 48};
  const plotW = w - pad.left - pad.right;
  const stripH = 14;
  const stripGap = 5;
  const plotH = h - pad.top - pad.bottom - stripH - stripGap;

  const radius = common.radius;
  const maxR = radius[radius.length - 1];
  const xOf = rM => pad.left + (Math.max(0, Math.min(maxR, rM)) / maxR) * plotW;

  ctx.clearRect(0, 0, w, h);
  ctx.fillStyle = 'rgba(8, 13, 27, 0.55)';
  ctx.fillRect(pad.left, pad.top, plotW, plotH);

  // Shaded current Moon-disk radial span [max(0, r_c - R_moon), min(maxR, r_c + R_moon)]
  const rCenter = Math.hypot(state.x_m, state.y_m);
  const rLo = Math.max(0, rCenter - manifest.moon_radius_m);
  const rHi = Math.min(maxR, rCenter + manifest.moon_radius_m);
  const xLo = xOf(rLo);
  const xHi = xOf(rHi);
  ctx.fillStyle = 'rgba(235, 162, 95, 0.16)';
  ctx.fillRect(xLo, pad.top, Math.max(2, xHi - xLo), plotH);
  ctx.strokeStyle = 'rgba(240, 184, 128, 0.45)';
  ctx.lineWidth = 1;
  ctx.strokeRect(xLo + 0.5, pad.top + 0.5, Math.max(1, xHi - xLo - 1), plotH - 1);

  // Log Y range: [1e-6, 1.5] (extend down to 1e-8 if very dark aerosol eclipse)
  const yMinVal = Math.min(...field.relativeY);
  const logMin = yMinVal < 1e-6 ? -8 : -6;
  const logMax = 0.25;
  const yOf = val => {
    const lv = Math.log10(Math.max(10 ** logMin, val));
    const frac = (lv - logMin) / (logMax - logMin);
    return pad.top + plotH * (1 - Math.max(0, Math.min(1, frac)));
  };

  // Horizontal log grid
  ctx.strokeStyle = 'rgba(140, 157, 185, 0.16)';
  ctx.lineWidth = 1;
  ctx.font = '10px "Avenir Next", "Segoe UI", sans-serif';
  ctx.fillStyle = '#8d9fb8';
  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';
  const expTicks = logMin === -8 ? [0, -2, -4, -6, -8] : [0, -2, -4, -6];
  for (const exp of expTicks) {
    const y = yOf(10 ** exp);
    ctx.beginPath();
    ctx.moveTo(pad.left, y);
    ctx.lineTo(pad.left + plotW, y);
    ctx.stroke();
    ctx.fillText(exp === 0 ? '1' : `10^${exp}`, pad.left - 6, y);
  }

  // Dashed umbra boundary line
  const umbraX = xOf(manifest.boundaries_m[0]);
  ctx.save();
  ctx.setLineDash([4, 3]);
  ctx.strokeStyle = 'rgba(165, 196, 232, 0.65)';
  ctx.lineWidth = 1.1;
  ctx.beginPath();
  ctx.moveTo(umbraX, pad.top);
  ctx.lineTo(umbraX, pad.top + plotH + stripGap + stripH);
  ctx.stroke();
  ctx.restore();

  ctx.fillStyle = '#9bc4ee';
  ctx.font = '10px "PingFang SC", sans-serif';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'bottom';
  ctx.fillText('本影边缘', umbraX + 5, pad.top + plotH - 4);

  // Relative brightness curve
  ctx.beginPath();
  for (let i = 0; i < radius.length; i++) {
    const x = xOf(radius[i]);
    const y = yOf(field.relativeY[i]);
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  }
  ctx.strokeStyle = '#f09458';
  ctx.lineWidth = 2;
  ctx.stroke();

  // Moon-center point dot on the curve
  const yCenter = sample(field.relativeY, radius, rCenter, 1)[0];
  const cx = xOf(rCenter);
  const cy = yOf(yCenter);
  ctx.beginPath();
  ctx.arc(cx, cy, 4, 0, Math.PI * 2);
  ctx.fillStyle = '#ffffff';
  ctx.fill();
  ctx.strokeStyle = '#d96f34';
  ctx.lineWidth = 1.6;
  ctx.stroke();

  // Bottom horizontal color strip rendered at current EV (cached per field+ev)
  const stripY = pad.top + plotH + stripGap;
  const stripCanvas = getProfileStrip(field.rgb, radius, state.ev);
  ctx.drawImage(stripCanvas, pad.left, stripY, plotW, stripH);
  // Crisp border around strip + Moon span bracket on strip
  ctx.strokeStyle = 'rgba(180, 198, 224, 0.35)';
  ctx.lineWidth = 1;
  ctx.strokeRect(pad.left + 0.5, stripY + 0.5, plotW - 1, stripH - 1);

  ctx.strokeStyle = '#ffffff';
  ctx.lineWidth = 1.6;
  ctx.strokeRect(xLo + 0.5, stripY + 0.5, Math.max(2, xHi - xLo - 1), stripH - 1);

  // X ticks
  ctx.fillStyle = '#9db0c8';
  ctx.font = '10px "Avenir Next", "Segoe UI", sans-serif';
  ctx.textBaseline = 'top';
  for (const km of [0, 2000, 4600, 7000, 9000]) {
    ctx.textAlign = km === 0 ? 'left' : km === 9000 ? 'right' : 'center';
    ctx.fillText(km === 9000 ? '9000 km' : String(km), xOf(km * 1000), stripY + stripH + 5);
  }

  // Axis caption top-left + legend for Moon span
  ctx.fillStyle = '#8d9fb8';
  ctx.font = '10px "PingFang SC", sans-serif';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'bottom';
  ctx.fillText('相对满月照度（对数）', pad.left, pad.top - 5);

  ctx.fillStyle = '#e7ba8c';
  ctx.textAlign = 'right';
  ctx.fillText('■ 当前月盘区间', pad.left + plotW, pad.top - 5);
}
