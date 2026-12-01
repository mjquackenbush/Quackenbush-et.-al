#!/usr/bin/env python3
"""Immunoblot lane quantification for LI-COR Odyssey CLx acquisition TIFFs.

Usage: python3 quant_lanes_all.py /path/to/rawimagesMQ127 [output_dir]
Requires: numpy, tifffile, pillow, scipy, matplotlib

See README.md for the method, the lane-ROI coordinate format and the outputs.
"""
import sys, os, glob, re, numpy as np, tifffile
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

FILES = {   # image key -> raw 800-channel TIFF (relative to the folder)
    '4wk':      '4wk accquisition file/0018424_01_800.TIF',
    '6wk':      '6wk accquisition file/0018425_01_800.TIF',
    '8wk_anti': '8wk csf1r accquisition file/0018085_01_800.TIF',
    '8wk_iso':  '8wk rat igg accquisition file/0018084_01_800.TIF',
}
TIMEPOINT = {'4wk': '4wk', '6wk': '6wk', '8wk_anti': '8wk', '8wk_iso': '8wk'}
DISPLAY = {
    '4wk':      ['4wk_RatIgG2a_L_vs_anti-CSF1R_R.tif'],
    '6wk':      ['6Wk_RatIgG2a_L_vs_anti-CSF1R_R.tif'],
    '8wk_iso':  ['RatIgG2a-8-27-25-timept.tif', '8wk_RatIgG2a-8-27-25-timept.tif'],
    '8wk_anti': ['aCSF1R-8-27-25-timept.tif', '8wk_aCSF1R-8-27-25-timept.tif'],
}
DISPLAY_SCALE = {'4wk': 2.3762, '6wk': 5.285, '8wk_iso': 7.70, '8wk_anti': 7.70}
TITLE = {'4wk': '4 wk: Isotype (Rat IgG2a kappa) left | anti-CSF1R right',
         '6wk': '6 wk: Isotype (Rat IgG2a kappa) left | anti-CSF1R right',
         '8wk_iso': '8 wk: Isotype (Rat IgG2a kappa)', '8wk_anti': '8 wk: anti-CSF1R'}
PURPLE, BLUE = (128, 0, 255), (0, 90, 255)

LANES = {
    '4wk': {
        'Isotype 1': [(46.29, 99.86, 141.86), (69.44, 93.13, 135.13), (105.21, 84.71, 126.71), (157.81, 74.16, 116.16), (185.17, 67.74, 109.74), (263.02, 67.11, 109.11), (311.42, 67.11, 109.11)],
        'Isotype 2': [(46.29, 156.20, 198.20), (69.44, 150.31, 192.31), (105.21, 139.79, 181.79), (157.81, 126.93, 168.93), (185.17, 120.93, 162.93), (263.02, 116.93, 158.93), (311.42, 116.93, 158.93)],
        'anti-CSF1R 1': [(42.08, 268.96, 308.96), (311.42, 268.96, 308.96)],
        'anti-CSF1R 2': [(42.00, 315.50, 355.50), (311.00, 315.50, 355.50)],
    },
    '6wk': {
        'Isotype 1': [(56.95, 58.69, 97.69), (323.18, 58.69, 97.69)],
        'Isotype 2': [(56.95, 105.52, 144.52), (323.18, 105.52, 144.52)],
        'anti-CSF1R 1': [(56.95, 254.84, 294.34), (323.18, 254.84, 294.34)],
        'anti-CSF1R 2': [(56.95, 303.29, 342.79), (323.18, 303.29, 342.79)],
    },
    '8wk_anti': {
        'anti-CSF1R 1': [(18.87, 57.97, 101.97), (286.16, 57.97, 101.97)],
        'anti-CSF1R 2': [(18.87, 112.53, 156.53), (286.16, 112.53, 156.53)],
    },
    '8wk_iso': {
        'Isotype 1': [(18.87, 62.52, 103.52), (286.16, 62.52, 103.52)],
        'Isotype 2': [(18.87, 110.69, 151.69), (286.16, 110.69, 151.69)],
    },
}


def read_bg_settings(tif_path):
    """Parse BackgroundMethod / BackgroundWidth / BackgroundSegments from the matching *_acq.txt."""
    acq = re.sub(r'_(700|800)\.TIF$', '_acq.txt', tif_path, flags=re.I)
    cfg = {}
    with open(acq, errors='ignore') as f:
        for line in f:
            if '=' in line:
                k, v = line.strip().split('=', 1); cfg[k.strip()] = v.strip()
    method, width, seg = cfg.get('BackgroundMethod'), int(cfg.get('BackgroundWidth', 3)), cfg.get('BackgroundSegments')
    if method != 'Median' or seg != 'All':
        print(f'WARNING {os.path.basename(acq)}: BackgroundMethod={method}, Segments={seg}; '
              'this script implements Median/All only.', file=sys.stderr)
    return method, width, seg

def roi_mask(shape, poly):
    pts = [(l, y) for y, l, r in poly] + [(r, y) for y, l, r in reversed(poly)]
    im = Image.new('L', (shape[1], shape[0]), 0)
    ImageDraw.Draw(im).polygon(pts, fill=1)
    return np.array(im, bool)

def lane_signal(img, poly, w):
    m = roi_mask(img.shape, poly)
    ring = ndi.binary_dilation(m, iterations=w) & ~m          # border ring, all sides
    ring &= img > 0.5 * np.median(img[m])                      # on-membrane pixels only
    bg = np.median(img[ring])
    return (img[m] - bg).sum(), bg, int(m.sum())

def quantify(root):
    rows = []
    for key, rel in FILES.items():
        path = f'{root}/{rel}'
        img = tifffile.imread(path).astype(float)
        method, w, seg = read_bg_settings(path)
        for lane, poly in LANES[key].items():
            sig, bg, area = lane_signal(img, poly, w)
            rows.append(dict(timepoint=TIMEPOINT[key], group='Isotype' if lane.startswith('Iso') else 'anti-CSF1R',
                             lane=int(lane[-1]), area_px=area, bg=bg, border_px=w, signal=sig))
    folds = []
    for tp in ['4wk', '6wk', '8wk']:
        iso = np.mean([r['signal'] for r in rows if r['timepoint'] == tp and r['group'] == 'Isotype'])
        for r in rows:
            if r['timepoint'] == tp and r['group'] == 'anti-CSF1R':
                folds.append((tp, r['lane'], r['signal'] / iso))
    return rows, folds

def write_csvs(rows, folds, out):
    with open(f'{out}/lane_signal.csv', 'w') as f:
        f.write('timepoint,group,lane,area_px,border_px,bg_median,signal\n')
        for r in rows:
            f.write(f"{r['timepoint']},{r['group']},{r['lane']},{r['area_px']},{r['border_px']},{r['bg']:.2f},{r['signal']:.0f}\n")
    with open(f'{out}/fold_change.csv', 'w') as f:
        f.write('timepoint,lane,fold_change_vs_mean_isotype\n')
        for tp, ln, v in folds: f.write(f'{tp},{ln},{v:.2f}\n')

def plot_fold(rows, folds, out):
    """Two-panel figure: lane signal (bars = mean of 2 lanes, dots = lanes) and fold change vs isotype."""
    tps = ['4wk', '6wk', '8wk']; lab = ['4 wk', '6 wk', '8 wk']
    pur, blu = tuple(c / 255 for c in (75, 40, 150)), tuple(c / 255 for c in (25, 80, 160))
    pur_f, blu_f = (0.85, 0.80, 0.93), (0.73, 0.82, 0.93)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.5, 4.6), gridspec_kw=dict(width_ratios=[1.15, 1]))
    wd = 0.36
    for i, tp in enumerate(tps):
        for g, off, fc, ec in (('Isotype', -wd / 2 - 0.02, pur_f, pur), ('anti-CSF1R', wd / 2 + 0.02, blu_f, blu)):
            v = [r['signal'] for r in rows if r['timepoint'] == tp and r['group'] == g]
            a1.bar(i + off, np.mean(v), wd, color=fc, edgecolor=ec, lw=1.6, zorder=2,
                   label=('Rat IgG2a k' if g == 'Isotype' else 'anti-CSF1R') if i == 0 else None)
            a1.scatter([i + off + d for d in (-0.05, 0.05)][:len(v)], v, color=ec, s=14, zorder=3)
        iso = np.mean([r['signal'] for r in rows if r['timepoint'] == tp and r['group'] == 'Isotype'])
        anti = [x[2] for x in folds if x[0] == tp]
        a2.bar(i, np.mean(anti), 0.62, color=blu_f, edgecolor=blu, lw=1.6, zorder=2)
        a2.scatter([i - 0.05, i + 0.05][:len(anti)], anti, color=blu, s=14, zorder=3)
        a2.text(i, np.mean(anti) + 0.08 if False else max(anti) + 0.12, f'{np.mean(anti):.2f}\u00d7', ha='center', fontsize=8)
    a1.set_xticks(range(3)); a1.set_xticklabels(lab); a1.set_ylim(0, None)
    a1.set_ylabel('Lane Signal (Image Studio-style,\nintensity units \u00d7 px)')
    a1.legend(frameon=False, fontsize=8, loc='upper left')
    a2.axhline(1, ls='--', color='gray', lw=0.9, zorder=1)
    a2.set_xticks(range(3)); a2.set_xticklabels(lab); a2.set_ylim(0, None)
    a2.set_ylabel('Fold change\n(anti-CSF1R / isotype)')
    for a in (a1, a2): a.spines[['top', 'right']].set_visible(False)
    fig.suptitle('Antibody reactivity to metastatic tumor cell proteins', fontsize=10, fontweight='bold')
    fig.tight_layout(); fig.savefig(f'{out}/fold_change_ImageStudio_style.png', dpi=300)
    fig.savefig(f'{out}/fold_change_ImageStudio_style.pdf'); plt.close(fig)

def get_font(size):
    """TrueType font if one can be found (works on old and new Pillow), else Pillow's default."""
    for p in ['/System/Library/Fonts/Helvetica.ttc', '/Library/Fonts/Arial.ttf', '/System/Library/Fonts/Supplemental/Arial.ttf',
              '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf', 'DejaVuSans.ttf', 'Arial.ttf']:
        try: return ImageFont.truetype(p, size)
        except Exception: pass
    return ImageFont.load_default()

def text_w(d, t, font):
    try: return d.textlength(t, font=font)
    except Exception: return len(t) * 10

def draw_overlays(root, out):
    for key in LANES:
        path = next((p for n in DISPLAY[key] for p in glob.glob(f'{root}/{n}')), None)
        if not path:
            print(f'(no display export found for {key}; overlay skipped)', file=sys.stderr); continue
        arr = tifffile.imread(path)
        im = Image.fromarray(arr).convert('RGB')
        s = DISPLAY_SCALE[key]; W, H = im.size
        fs = max(18, W // 45); font = get_font(fs)
        hdr = int(fs * 3.2); canvas = Image.new('RGB', (W, H + hdr), 'white'); canvas.paste(im, (0, hdr))
        d = ImageDraw.Draw(canvas); d.text((10, 6), TITLE[key], fill='black', font=font)
        for name, poly in LANES[key].items():
            col = PURPLE if name.startswith('Iso') else BLUE
            pts = [(l * s, y * s + hdr) for y, l, r in poly] + [(r * s, y * s + hdr) for y, l, r in reversed(poly)]
            d.line(pts + [pts[0]], fill=col, width=max(3, int(s * 0.6)))
            x = sum((l + r) / 2 for y, l, r in poly) / len(poly) * s
            t = ('Iso ' if name.startswith('Iso') else 'anti ') + name[-1]
            d.text((x - text_w(d, t, font) / 2, hdr - fs * 1.4), t, fill=col, font=font)
        canvas.save(f'{out}/lane_segmentation_{key}.png')

def main(root, out):
    os.makedirs(out, exist_ok=True)
    rows, folds = quantify(root)
    write_csvs(rows, folds, out); plot_fold(rows, folds, out); draw_overlays(root, out)
    for r in rows: print(r['timepoint'], r['group'], r['lane'], f"bg={r['bg']:.2f}", f"signal={r['signal']:.0f}")
    for tp, ln, v in folds: print('fold', tp, 'anti lane', ln, f'{v:.2f}')
    print('outputs in', out)

if __name__ == '__main__':
    root = sys.argv[1].rstrip('/')
    main(root, sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, 'quant_output'))
