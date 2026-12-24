# Single walkers: low - high - low at a crossing

Label-free. Scripts: `wb_lib.py`, `wb_toys.py` (first measure), `wb_aligned.py` (second), `wb_run.py`, `wb_hmm.py`.

## Toy calibration (before any real network)
- `wb_toys.py`: counting bursts in single walkers' windows gives nearly the same numbers for modules, a boundary-free ring and a random network. Failed; not run on real data.
- `wb_aligned.py toys` (walkers lined up on crossings between Leiden communities), rise in genes visited at the crossing:

| Window | tight modules | leaky modules | ring | random |
|---|---|---|---|---|
| 8 | +16% | +15% | +13% | +14% |
| 32 | +12% | +7% | +3% | +4% |
| 128 | +17% | +3% | +1% | +1% |

## Stated before running the real networks
- Window 8 shows a rise in every network (a crossing step is always a move), so it is not evidence.
- A rise at windows 32 or 128 counts only if it exceeds the ring's (+3%, +1%) and the rewired control's.
- Expectation: M3D and yeast fall between the ring and the tight modules; rewired stays at or below 4%.
