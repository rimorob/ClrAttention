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

## Outcomes so far (23 Dec; interpretation under review)
- Real networks, lined up on community crossings, genes visited in a 128-step window far from / at a crossing: M3D 4.8 / 15.0, yeast 10.1 / 18.2; rewired +1%. The stated expectation (between ring and tight modules) was wrong: the rise is far larger.
- Shuffled community labels remove the rise, but this control is not matched: with shuffled labels nearly every move counts as a crossing.
- Two-state model per starting gene (`wb_hmm.py`): finds planted modules (AUC 1.00 tight, 0.96 leaky) but also reports leave-home transitions on the ring. Overlap of homes among members: tight 0.76, leaky 0.30, ring 0.81, random 0.19. Neither version passes the ring control; not run on real data.

## Opus review (23 Dec; reviewer's numbers, scripts in `opus_review/`, not reproduced by me)
- The lined-up rise on real networks is not evidence of dumbbells: conditioning on a crossing selects escapes from traps, the aligned shape is symmetric by construction for a near-reversible walk, Leiden boundaries sit on low-traffic edges by design, and neither control was matched.
- The traps are one-way sinks of the directed top-50, width-1 operator. On the reversible operator (lazy walk on W + W transposed) the dip statistic is 0 at the 90th percentile of genes on M3D and yeast, and the largest implied-timescale ratio is 1.76 / 1.52, about that of a boundary-free geometric graph (1.4-1.6).
- Proposed statistic: exact per-gene exp(entropy of row i of P^t) against log t; score = depth of the deepest interior dip in its growth slope. Separates tight toy modules from ring, geometric and random graphs; does not see leaky modules per gene.
- Missing: a null from expression simulated on a continuous latent space with no clusters, run through the same pipeline; a check of whether a wider softmax removes the sinks.
