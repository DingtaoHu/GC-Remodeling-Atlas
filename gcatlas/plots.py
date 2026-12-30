"""Reference plots with editable PDF/SVG text. Each point is a specimen or grid bin."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

COLORS = {'Q1': '#3973A0', 'Q2': '#D29C48', 'Q3': '#739B91', 'Q4': '#C35656'}
STYLE = {'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.linewidth': .65,
         'axes.spines.top': False, 'axes.spines.right': False, 'axes.labelcolor': '#212931',
         'axes.edgecolor': '#444A50', 'pdf.fonttype': 42, 'svg.fonttype': 'none',
         'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.labelsize': 7,
         'ytick.labelsize': 7, 'axes.titlesize': 9, 'axes.titleweight': 'semibold'}


def _save(fig, dest, demo):
    if demo:
        fig.text(.5, .015, 'SYNTHETIC DATA  /  Software demonstration only', ha='center',
                 fontsize=7, color='#885245')
    for kind in ['pdf', 'svg', 'png']:
        fig.savefig(dest.with_suffix('.'+kind), dpi=250, bbox_inches='tight', pad_inches=.07)
    plt.close(fig)


@plt.rc_context(STYLE)
def comparison(frame, dest, demo=False):
    has_my = 'myeloid_pct' in frame and frame.myeloid_pct.notna().any()
    n = 2 if has_my else 1
    fig, axs = plt.subplots(1, n, figsize=(3.45*n, 3.2), squeeze=False)
    ax = axs[0, 0]
    ax.axvline(frame.attrs['remodeling_cutoff'], ls='--', lw=.8, c='#A2A5A7')
    ax.axhline(frame.attrs['contribution_cutoff'], ls='--', lw=.8, c='#A2A5A7')
    for q, c in COLORS.items():
        g = frame[frame.quadrant == q]
        ax.scatter(g.remodeling_pct, g.contribution_pct, s=24, color=c, edgecolor='white',
                   lw=.45, label=q, zorder=2)
    ax.set(xlabel='Four-state remodeling index (%)', ylabel='Weighted contribution (%)')
    ax.set_title('a   Primary tumor profiles', loc='left', pad=22)
    ax.legend(ncol=4, loc='lower left', bbox_to_anchor=(-.02, .995), frameon=False,
              markerscale=.9, handlelength=.9, columnspacing=1.1, fontsize=7, borderpad=0)
    if has_my:
        ax = axs[0, 1]
        rng = np.random.default_rng(11)
        names = []
        for j, (q, c) in enumerate(COLORS.items()):
            v = frame.loc[frame.quadrant == q, 'myeloid_pct'].dropna().to_numpy()
            names.append(f'{q}\nn={len(v)}')
            if len(v):
                ax.scatter(j + rng.uniform(-.18, .18, size=len(v)), v, s=18, c=c, alpha=.86,
                           edgecolors='white', linewidths=.35)
                ax.hlines(v.mean(), j-.26, j+.26, color='#232A33', lw=1.5)
        ax.set_xticks(range(4), names)
        ax.set(xlim=(-.5, 3.5), ylabel='Five states among myeloid cells (%)')
        ax.set_title('b   Myeloid composition', loc='left', pad=22)
        ax.legend(handles=[Line2D([], [], color='#232A33', label='Specimen mean', lw=1.5)],
                  loc='lower left', bbox_to_anchor=(0, 1), frameon=False, fontsize=7, borderpad=0)
    fig.tight_layout(rect=(0, .09 if demo else .03, 1, 1), w_pad=3)
    _save(fig, dest, demo)


@plt.rc_context(STYLE)
def spatial(w, dest, demo=False, step=8):
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.15))
    for ax, key, label, cmap in zip(axes, ('joint','epithelial_pct'),
                                   ('a   Endothelial–myeloid joint score',
                                    'b   Epithelial percentile'), ('viridis','magma')):
        # One square per actual grid position, with unmeasured areas transparent.
        ix = np.rint((w.x_um - w.x_um.min()) / step).to_numpy(dtype=int)
        iy = np.rint((w.y_um - w.y_um.min()) / step).to_numpy(dtype=int)
        field = np.full((iy.max()+1, ix.max()+1), np.nan)
        field[iy, ix] = w[key].to_numpy()
        extent = (w.x_um.min()-step/2, w.x_um.max()+step/2,
                  w.y_um.max()+step/2, w.y_um.min()-step/2)
        pts = ax.imshow(field, extent=extent, origin="upper", cmap=cmap, vmin=0,
                        vmax=1, interpolation="nearest")
        mask = np.zeros_like(field)
        mask[iy, ix] = w.hotspot.to_numpy(float)
        # Place contours at half-bin boundaries, including near the tissue edge.
        xx = w.x_um.min() + np.arange(-1, field.shape[1]+1)*step
        yy = w.y_um.min() + np.arange(-1, field.shape[0]+1)*step
        for color, width in [('#333943', 1.4), ('white', .8)]:
            ax.contour(xx, yy, np.pad(mask, 1), levels=[.5], colors=color, linewidths=width)
        ax.set_xlim(extent[:2])
        ax.set_ylim(extent[2:])
        ax.set_title(label, loc='left', pad=8)
        ax.set(aspect='equal', xlabel='x (µm)', ylabel='y (µm)')
        cb = fig.colorbar(pts, ax=ax, shrink=.65, pad=.025, ticks=[0, .5, 1])
        cb.outline.set_visible(False)
    fig.text(.5,.085 if demo else .025, 'White outlines mark the same joint hotspots in both maps',
             fontsize=7, ha='center')
    fig.tight_layout(rect=(0, .11 if demo else .07, 1, 1))
    _save(fig, dest, demo)
