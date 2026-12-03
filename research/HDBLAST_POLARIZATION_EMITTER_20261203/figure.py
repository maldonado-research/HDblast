"""Plot the early emitted field and the first shell potential ascent."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    d = json.loads((args.results_dir / "barrier/results.json").read_text())
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.2, 4.4), layout="constrained")
    styles = [('nominal_prescribed', 'Prescribed pulse', '#343b45', '--'),
              ('nominal_w1', 'One oscillator', '#087675', '-'),
              ('nominal_two_mode', 'Two oscillators', '#b14320', '-')]
    for name, label, color, style in styles:
        curve = d["nominal_curves"][name]
        left.plot(d['tube_times'], curve['inward_field'], label=label,
                  color=color, linestyle=style, linewidth=1.8)
        right.plot(d['shell_times'], curve['shell_scalar'],
                   color=color, linestyle=style, linewidth=1.8)
    left.axhline(0, color='#9ba4a8', linewidth=.6)
    right.axhspan(d['phi_start'], d['phi_top'], color='#e6e2d5', zorder=-1)
    right.text(.001, .0107, 'first potential rise', ha='left', fontsize=9, color='#575143')
    left.set(title='Wave leaving the emitter', xlabel='Emitter proper time',
             ylabel='Inward electric field')
    right.set(title='Response on the shell', xlabel='Shell proper time', ylabel='Shell scalar')
    left.legend(frameon=False, fontsize=9)
    for ax in (left, right):
        ax.spines[['right', 'top']].set_visible(False)
        ax.grid(axis='y', alpha=.19)
        ax.margins(x=0)
    fig.suptitle('How a finite-energy source drives the shell', fontsize=15)
    fig.savefig(args.output, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
