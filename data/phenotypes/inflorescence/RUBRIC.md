# Inflorescence architecture rubric

Score the typical flowering shoot of a wild-type plant of the species, as described in floras.
If the genus is uniform and the species poorly known, score from the genus with confidence low.

Columns (tab-separated):
- `sp`, `species`: copied from the input.
- `infl_type`, one of:
  - `solitary`: single flowers (terminal or axillary), not grouped into an inflorescence
  - `simple_indeterminate`: flowers on one unbranched axis that keeps growing (raceme, spike, catkin, spadix, simple umbel, single head/capitulum, single spikelet)
  - `cymose`: determinate branching, each axis ends in a flower and growth continues from side branches (dichasium, monochasium, cincinnus/scorpioid cyme, glomerule of cymes)
  - `compound`: branched inflorescence whose branches bear flowers or flower groups (panicle, thyrse, compound raceme/spike, compound umbel, corymb or panicle of heads, panicle of spikelets)
  - `not_applicable`: no flowers (non-angiosperm) or flowering not described
- `branching_order`: nested levels of inflorescence axes, counting a head, spikelet or simple umbel as ONE level:
  0 = solitary flower; 1 = flowers (or florets) borne directly on one axis (raceme, spike, catkin, single head, simple umbel, single spikelet, simple 3-flowered cyme);
  2 = branches bearing flower groups or flowers (panicle with flowers on primary branches, compound umbel, raceme of heads, panicle of spikelets, compound dichasium);
  3 = three or more levels (decompound panicles, panicles of compound units, heads in compound corymbs, repeatedly branched cymes).
- `determinacy`: `determinate` (main axis ends in a flower: solitary terminal, cymes), `indeterminate` (main axis does not end in a flower: racemes, spikes, panicles of racemose type, heads), `mixed` (thyrse: indeterminate main axis with cymose side branches), or `NA`.
- `confidence`: high / medium / low.
- `note`: short botanical description supporting the score (e.g. "terminal panicle of cymes", "compound umbel of 10-20 umbellets").
