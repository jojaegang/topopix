# TopoPix: exhaustive topology enumeration of AMOLED pixel circuits

Code and data for the paper "TopoPix: Exhaustive Topology Enumeration of One-Capacitor AMOLED Pixel Circuits With a Diode-Connected Driving TFT" by Jaegang Jo,
[arXiv:2612.50726](https://arxiv.org/abs/2612.50726).

TopoPix lists every voltage-programmed pixel circuit with up to six switching transistors and one capacitor in which the
threshold voltage is compensated by diode-connecting the driving transistor. It also compares the resulting circuits in ngspice and generates
layouts of the 7T1C circuits to include the wiring capacitance.

## Requirements

Python 3.11 with the packages in `requirements.txt`. The simulations also need [ngspice](https://ngspice.sourceforge.io/). Set the
environment variable `NGSPICE` to the path of its console program.

```
pip install -r requirements.txt
python scripts/enumerate_7t1c.py
python scripts/crosscheck_7t1c.py
python scripts/match_published_7t1c.py
```

These three commands need no simulator. They print the lists of circuits, count them again with a different algorithm, and look up the
published circuits. Run all commands from the top folder. Scripts write their results to `output/` and replace the files there.

## Contents

| Folder | Contents |
| --- | --- |
| `scripts/` | Enumeration, simulation, layout generation, and figures |
| `circuits/` | Published circuits as connection lists, leakage data, and the device model |
| `output/` | Results behind the numbers in the paper |
| [`docs/SIMULATION.md`](docs/SIMULATION.md) | Appendix of the paper: simulation conditions, layout rules, and the 6T1C circuits |

| Part of the paper | Script |
| --- | --- |
| Lists of circuits, Table III, and Table S3 | `enumerate_7t1c.py`, `tabulate_paper1.py` |
| Second count with a different algorithm, and the search with seven switches | `crosscheck_7t1c.py` |
| Circuits rejected at each phase, Fig. 1 | `sieve_7t1c.py` |
| Published circuits, Table IV | `match_published_7t1c.py` |
| 7T1C simulations, Fig. 3 | `compare_spice_7t1c.py`, `sensitivity_spice_7t1c.py` |
| 6T1C simulations, Fig. S1, and Table S2 | `compare_spice_6t1c.py`, `check_6t1c.py` |
| Layouts and extracted capacitances, Fig. 4 and Fig. 5 | `search_cells.py 5x11`, `compare_cells.py 5x11 main other shield` |
| Overlap capacitance and channel charge | `check_capacitance_charge.py` |
| Figures | `draw_paper1_figures.py` |

## Repeating the calculations

The results in `output/` are enough to draw the figures. The following commands calculate them again. The layout search and the
simulations take the most time.

```
python scripts/tabulate_paper1.py
python scripts/crosscheck_7t1c.py [--two-rails | --allow-init-current | --global-emission | --global-emission --allow-init-current | --internal-node]
python scripts/crosscheck_7t1c.py --plate-vdd [--no-data-init]
python scripts/crosscheck_7t1c.py --seven-switches
python scripts/sieve_7t1c.py --check
python scripts/compare_spice_7t1c.py aged60 [--20hz]
python scripts/compare_spice_7t1c.py agedRT [--20hz]
python scripts/compare_spice_7t1c.py freshRT
python scripts/sensitivity_spice_7t1c.py one
python scripts/sensitivity_spice_7t1c.py random 40
python scripts/compare_spice_6t1c.py main
python scripts/compare_spice_6t1c.py joined
python scripts/compare_spice_6t1c.py one
python scripts/compare_spice_6t1c.py random
python scripts/check_6t1c.py
python scripts/search_cells.py 5x11
python scripts/compare_cells.py 5x11 main other shield
python scripts/check_capacitance_charge.py overlap
python scripts/check_capacitance_charge.py charge
python scripts/check_capacitance_charge.py dual
python scripts/check_capacitance_charge.py mesh
python scripts/draw_paper1_figures.py
```

A command with options in brackets is run once without them and once with each choice. The figures need the Arial font. Figs. 1 to 5 are
written to `manuscript/figures/` and Fig. S1 to `docs/`.

## Names used in the code

- Nodes: `D` is the data line, `R` is Vinit, `N` is the gate, `S` is the source, `X` is the drain, `A` is the anode, and `P` is the
  capacitor plate opposite the gate.
- `simple` is single-phase switching and `free` is two-phase switching.
- In the simulation results, `A` and `B` before the dash are the capacitor to VDD and to Vinit. `R*`, `A`, and `N` after the dash are
  separate-switch, anode-tied, and gate-tied initialization. With `R*`, the anode is reset during programming, and in the other
  circuits it is reset during initialization. `6A`, `6N`, and `6X` are the 6T1C circuits of Fig. S1. `/1` and `/2` give the number of dual-gate switches.
- `5x11` is the grid of the 27.5 um x 55 um cell.

## Limits of the data

The leakage current is fitted to values read from the figures of K. C. Moon and J.-H. Jeon, *Electronics* 15, 2226 (2026),
https://doi.org/10.3390/electronics15102226 (CC BY 4.0). The on-state transistor model, the OLED model, and the layer thicknesses are
assumed. The device model is not a foundry model, and no circuit was fabricated.

Claude (Anthropic) was used to develop the code, and Codex (OpenAI) and Gemini (Google) were used to review it.

## Citation

```bibtex
@misc{jo2026topopix,
  title         = {{TopoPix}: Exhaustive Topology Enumeration of One-Capacitor {AMOLED} Pixel Circuits With a Diode-Connected Driving {TFT}},
  author        = {Jaegang Jo},
  year          = {2026},
  eprint        = {2612.50726},
  archivePrefix = {arXiv},
  primaryClass  = {physics.app-ph},
  url           = {https://arxiv.org/abs/2612.50726}
}
```

## License

MIT, see `LICENSE`. The leakage values keep the license of their source.
