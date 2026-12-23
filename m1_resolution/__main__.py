"""Run the M1 resolution study from the archived water balance states."""
from pathlib import Path
import sys

import audit
import figure
import inference
import maps
import robustness
import scores

if not __debug__:
    raise RuntimeError('Use standard Python mode so numerical checks remain enabled')
if len(sys.argv) not in (2,3):
    raise SystemExit('Usage: python m1_resolution MAP_OUTPUT [L4_RECOVERY]')

audit.controls()
out = Path(sys.argv[1])
sites = maps.collect(out)
pixels = scores.pixel_data(sites)
days = scores.comparisons(pixels)
units = scores.summers(days)
inference.report(units,days)
robustness.report(pixels,units,days)
audit.verify(out,units)
figure.main()
if len(sys.argv)==3:
    from detail import evaluate
    evaluate(out,Path(sys.argv[2]),sites,pixels)
